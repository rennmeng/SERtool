//! ser_tool - optional compiled accelerator for SERtool.
//!
//! Implements the same prefix-sum scanning algorithm as the Python kernel
//! (scripts/scan.py), multithreaded over sequence chunks via rayon:
//!
//! - ASCII sequences are laid into one byte buffer per chunk; every
//!   sequence start stays congruent to 0 modulo the sliding stride and
//!   sequences are separated by 0x00 bytes, so stride sampling and
//!   boundary exclusion are pure mask operations.
//! - Per pattern word, one boolean array of match-start flags is built
//!   once and prefix-summed; every window's hit count is a single
//!   subtraction (O(N) per (window, threshold) config instead of the
//!   naive O(N*W) recount).
//!
//! Built as a cdylib and imported by scripts/scan.py as `ser_tool` when
//! present. Build:
//!
//!   cd rust && cargo build --release
//!   Linux:   cp target/release/libser_tool.so ../ser_tool.so
//!   Windows: copy target/release/ser_tool.dll ../ser_tool.pyd
//!
//! The dataset handed to `prepare_dataset` is kept in memory (about 11
//! bytes/residue plus 4 bytes/residue/word); call `forget_dataset` to
//! release it.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

const CHUNK_TARGET: usize = 16_000_000;

/// A window whose hit count reached the threshold (0-based, end exclusive).
#[pyclass]
#[derive(Debug)]
pub struct HitInfo {
    #[pyo3(get)]
    pub gene_name: String,
    #[pyo3(get)]
    pub window_start: usize,
    #[pyo3(get)]
    pub window_end: usize,
    #[pyo3(get)]
    pub window_sequence: String,
    #[pyo3(get)]
    pub window_size: usize,
    #[pyo3(get)]
    pub hit_count: u32,
}

struct Chunk {
    buf: Vec<u8>,
    cs_pad: Vec<i32>,
    starts: Vec<usize>,
    ends: Vec<usize>,
    names: Vec<String>,
    seqs: Vec<String>,
    word_cs: Mutex<HashMap<String, Vec<i32>>>,
}

struct Prepared {
    chunks: Vec<Chunk>,
}

fn prepared_cache() -> &'static Mutex<HashMap<String, Arc<Prepared>>> {
    static CACHE: OnceLock<Mutex<HashMap<String, Arc<Prepared>>>> = OnceLock::new();
    CACHE.get_or_init(|| Mutex::new(HashMap::new()))
}

fn build_chunk(chunk: &[(String, String)], step: usize) -> Chunk {
    let mut parts: Vec<Vec<u8>> = Vec::with_capacity(chunk.len() * 2);
    let mut starts = Vec::with_capacity(chunk.len());
    let mut ends = Vec::with_capacity(chunk.len());
    let mut names = Vec::with_capacity(chunk.len());
    let mut seqs = Vec::with_capacity(chunk.len());
    let mut pos = 0usize;
    for (name, s) in chunk {
        let b = s.as_bytes();
        // align every sequence start to a multiple of `step` (same formula
        // as the Python kernels): len + pad == 0 (mod step)
        let pad = (step - (b.len() + 1) % step) % step + 1;
        names.push(name.clone());
        seqs.push(s.clone());
        starts.push(pos);
        ends.push(pos + b.len());
        parts.push(b.to_vec());
        parts.push(vec![0u8; pad]);
        pos += b.len() + pad;
    }
    let buf = parts.concat();
    let mut cs_pad = vec![0i32; buf.len() + 1];
    let mut acc = 0i32;
    for (i, byte) in buf.iter().enumerate() {
        if *byte == 0 {
            acc += 1;
        }
        cs_pad[i + 1] = acc;
    }
    Chunk {
        buf,
        cs_pad,
        starts,
        ends,
        names,
        seqs,
        word_cs: Mutex::new(HashMap::new()),
    }
}

fn scan_chunk(chunk: &Chunk, words: &[String], window_size: usize,
              min_hit: u32, step: usize) -> Vec<HitInfo> {
    let n_buf = chunk.buf.len();
    if window_size == 0 || window_size > n_buf {
        return Vec::new();
    }
    let n_w = n_buf - window_size + 1;

    let mut total = vec![0i32; n_w];
    {
        let mut cache = chunk.word_cs.lock().unwrap();
        for word in words {
            let lw = word.len();
            if lw == 0 || lw > window_size {
                continue;
            }
            let n_ok = n_buf - lw + 1;
            let cs = cache.entry(word.clone()).or_insert_with(|| {
                let mut ok = vec![true; n_ok];
                for (t, c) in word.bytes().enumerate() {
                    if c == b'.' {
                        continue;
                    }
                    for (i, b) in chunk.buf[t..t + n_ok].iter().enumerate() {
                        if *b != c {
                            ok[i] = false;
                        }
                    }
                }
                let mut cs = Vec::with_capacity(n_ok + 1);
                cs.push(0);
                for v in ok {
                    cs.push(cs.last().unwrap() + v as i32);
                }
                cs
            });
            let k = window_size - lw + 1;
            for i in 0..n_w {
                total[i] += cs[i + k] - cs[i];
            }
        }
    }

    let mut out: Vec<HitInfo> = Vec::new();
    for i in (0..n_w).step_by(step.max(1)) {
        if total[i] < min_hit as i32 {
            continue;
        }
        // a window is valid iff it contains no 0x00 separator byte
        if chunk.cs_pad[i + window_size] - chunk.cs_pad[i] != 0 {
            continue;
        }
        let k = chunk.starts.partition_point(|&s| s <= i).saturating_sub(1);
        let li = i - chunk.starts[k];
        out.push(HitInfo {
            gene_name: chunk.names[k].clone(),
            window_start: li,
            window_end: li + window_size,
            window_sequence: chunk.seqs[k][li..li + window_size].to_string(),
            window_size,
            hit_count: total[i] as u32,
        });
    }
    out
}

/// True if `text` matches `pattern`, where '.' matches any character.
fn matches_pattern(pattern: &str, text: &str) -> bool {
    pattern.len() == text.len()
        && pattern.bytes().zip(text.bytes()).all(|(p, t)| p == b'.' || p == t)
}

/// Count occurrences of any word inside the window, overlaps included.
fn count_hits_in_window(window: &str, words: &[&str]) -> u32 {
    let mut total = 0;
    for &word in words {
        if word.is_empty() { continue; }
        if word.contains('.') {
            let w_len = word.len();
            if w_len <= window.len() {
                for i in 0..=(window.len() - w_len) {
                    if matches_pattern(word, &window[i..i + w_len]) { total += 1; }
                }
            }
        } else {
            let mut s = 0;
            while let Some(pos) = window[s..].find(word) { total += 1; s += pos + 1; }
        }
    }
    total
}

/// Legacy entry point, unchanged signature and behaviour (web backend).
#[pyfunction]
fn scan_sequences_batch(
    _py: Python,
    sequences: &Bound<'_, PyDict>,
    words: Vec<String>,
    window_size: usize,
    min_hit: u32,
) -> PyResult<Vec<HitInfo>> {
    let seq_vec: Vec<(String, String)> = sequences
        .iter()
        .map(|(k, v)| {
            let key: String =
                k.extract().map_err(|_| PyErr::new::<PyValueError, _>("Dictionary key must be a string"))?;
            let value: String =
                v.extract().map_err(|_| PyErr::new::<PyValueError, _>("Sequence value must be a string"))?;
            if !value.is_ascii() {
                return Err(PyErr::new::<PyValueError, _>(format!(
                    "Sequence '{}' contains non-ASCII characters",
                    key
                )));
            }
            Ok((key, value))
        })
        .collect::<PyResult<_>>()?;

    let word_slices: Vec<&str> = words.iter().map(|s| s.as_str()).collect();

    let results: Vec<HitInfo> = seq_vec
        .into_par_iter()
        .flat_map(|(gene_name, sequence)| {
            let mut gene_hits = Vec::new();
            if sequence.len() < window_size {
                return gene_hits;
            }
            for i in 0..=(sequence.len() - window_size) {
                let window = &sequence[i..i + window_size];
                let hit_count = count_hits_in_window(window, &word_slices);
                if hit_count >= min_hit {
                    gene_hits.push(HitInfo {
                        gene_name: gene_name.clone(),
                        window_start: i,
                        window_end: i + window_size,
                        window_sequence: window.to_string(),
                        window_size,
                        hit_count,
                    });
                }
            }
            gene_hits
        })
        .collect();

    Ok(results)
}

/// Fit the linear threshold model `window = k * hit + b` from one or two
/// calibration points.
#[pyfunction]
fn calculate_k_b(
    hit1: u32,
    window1: usize,
    hit2: Option<u32>,
    window2: Option<usize>,
) -> PyResult<(f64, f64)> {
    if hit1 == 0 {
        return Err(PyErr::new::<PyValueError, _>("Hit1 must be > 0"));
    }
    if window1 == 0 {
        return Err(PyErr::new::<PyValueError, _>("Window1 must be > 0"));
    }

    let (k, b) = match (hit2, window2) {
        (Some(h2), Some(w2)) => {
            if h2 == 0 || h2 == hit1 {
                return Err(PyErr::new::<PyValueError, _>("Invalid second point"));
            }
            if w2 == 0 {
                return Err(PyErr::new::<PyValueError, _>("Window2 must be > 0"));
            }
            if w2 == window1 {
                return Err(PyErr::new::<PyValueError, _>(
                    "Window sizes of the two points must differ",
                ));
            }
            let k = (w2 as f64 - window1 as f64) / (h2 as f64 - hit1 as f64);
            if k <= 0.0 {
                return Err(PyErr::new::<PyValueError, _>(
                    "Calibration points must give a positive slope: the window must grow with the hit",
                ));
            }
            let b = window1 as f64 - k * hit1 as f64;
            (k, b)
        }
        (None, None) => (window1 as f64 / hit1 as f64, 0.0),
        _ => {
            return Err(PyErr::new::<PyValueError, _>(
                "Both hit2 and window2 must be provided",
            ));
        }
    };

    Ok((k, b))
}

/// Build (or replace) the prepared dataset stored under `token`.
///
/// Sequences must be ASCII (Python filters non-ASCII out beforehand; those
/// are scanned with the plain-Python kernel). Replaces any previously
/// prepared dataset (single-dataset cache, matching the Python side).
#[pyfunction]
fn prepare_dataset(py: Python, token: String, sequences: &Bound<'_, PyDict>,
                   step: usize) -> PyResult<()> {
    let mut items: Vec<(String, String)> = Vec::new();
    for (k, v) in sequences.iter() {
        let name: String = k.extract()?;
        let seq: String = v.extract()?;
        items.push((name, seq));
    }
    let step = step.max(1);
    let prepared = py.allow_threads(move || {
        let mut groups: Vec<Vec<(String, String)>> = Vec::new();
        let mut cur: Vec<(String, String)> = Vec::new();
        let mut clen = 0usize;
        for pair in &items {
            if !pair.1.is_ascii() {
                continue; // Python scans these with the fallback kernel
            }
            cur.push(pair.clone());
            clen += pair.1.len() + step + 2;
            if clen >= CHUNK_TARGET {
                groups.push(std::mem::take(&mut cur));
                clen = 0;
            }
        }
        if !cur.is_empty() {
            groups.push(cur);
        }
        let chunks: Vec<Chunk> = groups
            .par_iter()
            .map(|g| build_chunk(g, step))
            .collect();
        Prepared { chunks }
    });
    let mut cache = prepared_cache().lock().map_err(|_| {
        PyValueError::new_err("prepared-cache lock poisoned")
    })?;
    cache.clear();
    cache.insert(token, Arc::new(prepared));
    Ok(())
}

/// Release the prepared dataset stored under `token`.
#[pyfunction]
fn forget_dataset(token: String) -> PyResult<()> {
    let mut cache = prepared_cache().lock().map_err(|_| {
        PyValueError::new_err("prepared-cache lock poisoned")
    })?;
    cache.remove(&token);
    Ok(())
}

/// Drop the per-word prefix-sum caches of a prepared dataset.
///
/// The Python side calls this when the pattern words change (between tasks),
/// so a run with many single-letter patterns does not accumulate one
/// prefix-sum array per word for every chunk.
#[pyfunction]
fn clear_word_cache(token: String) -> PyResult<()> {
    let cache = prepared_cache().lock().map_err(|_| {
        PyValueError::new_err("prepared-cache lock poisoned")
    })?;
    if let Some(prepared) = cache.get(&token) {
        for chunk in &prepared.chunks {
            let mut word_cs = chunk.word_cs.lock().map_err(|_| {
                PyValueError::new_err("word-cache lock poisoned")
            })?;
            word_cs.clear();
        }
    }
    Ok(())
}

/// Scan one (window, threshold) config over the prepared dataset.
///
/// Hit counts use overlapping matching; the returned hit_count is the
/// unweighted total, identical to the Python kernel's semantics.
#[pyfunction]
fn scan_config(py: Python, token: String, words: Vec<String>,
               window_size: usize, min_hit: u32, step: usize) -> PyResult<Vec<HitInfo>> {
    if window_size == 0 {
        return Err(PyValueError::new_err("window_size must be >= 1"));
    }
    let prepared: Arc<Prepared> = {
        let cache = prepared_cache().lock().map_err(|_| {
            PyValueError::new_err("prepared-cache lock poisoned")
        })?;
        cache.get(&token).cloned().ok_or_else(|| {
            PyValueError::new_err("unknown dataset token; call prepare_dataset first")
        })?
    };
    let step = step.max(1);
    let hits = py.allow_threads(move || {
        prepared
            .chunks
            .par_iter()
            .flat_map_iter(|chunk| scan_chunk(chunk, &words, window_size, min_hit, step))
            .collect::<Vec<HitInfo>>()
    });
    Ok(hits)
}

#[pymodule]
fn ser_tool(_py: Python, m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction_bound!(scan_sequences_batch, m)?)?;
    m.add_function(wrap_pyfunction_bound!(calculate_k_b, m)?)?;
    m.add_function(wrap_pyfunction_bound!(prepare_dataset, m)?)?;
    m.add_function(wrap_pyfunction_bound!(scan_config, m)?)?;
    m.add_function(wrap_pyfunction_bound!(forget_dataset, m)?)?;
    m.add_function(wrap_pyfunction_bound!(clear_word_cache, m)?)?;
    m.add_class::<HitInfo>()?;
    Ok(())
}
