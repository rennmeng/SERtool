"""SERtool scanning CLI (SER detection).

Detection of Sequence-Enriched Regions (SER) in proteins and nucleic acids,
with no compiled dependencies. Supports --step (sliding stride) and --wstep
(window increment). Shared logic lives in scripts/ser_common.py.

Run via the project entry point:  python sertool.py scan PATTERN --input FILE
or directly:                      python scripts/scan.py PATTERN --input FILE

Scanning uses a vectorized prefix-sum kernel (numpy): per pattern word it
builds one boolean array of match start positions per sequence chunk and
derives every window's hit count with a single subtraction, which keeps
large datasets (tens of millions of residues) in the seconds range. numpy
is optional; without it, a plain-Python fallback kernel with identical
semantics is used. With Python 3.8 the compiled kernel shipped in scripts/
(ser_tool.*.so, built from scripts/rust/) is used instead; other Python versions
keep the numpy kernel. All three kernels return identical hits.
"""

import argparse
import math
import os
import re
import sys
import time
from functools import partial
from textwrap import dedent
from typing import Dict, List

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from scripts.ser_common import (Hit, calculate_k_b, cprint, load_sequences,
                                matches_pattern, parse_points, run_task,
                                setup_logger)

import uuid
from importlib.machinery import EXTENSION_SUFFIXES
from importlib.util import module_from_spec, spec_from_file_location

try:
    import numpy as _np
except ImportError:  # pragma: no cover - environment dependent
    _np = None


def _kernel_names():
    """ser_tool.* files next to this file (scripts/), whichever Python they were built for."""
    here = os.path.dirname(os.path.abspath(__file__))
    return sorted(n for n in os.listdir(here) if n.startswith('ser_tool.'))


def _load_accelerator():
    """Load the compiled kernel shipped in scripts/, if it fits this Python.

    The kernel's file name carries the Python ABI tag (for example
    ser_tool.cpython-38-x86_64-linux-gnu.so), so only a matching interpreter
    recognises it as an extension; any other Python version skips it and
    keeps the numpy kernel. A module without the expected entry point is
    ignored as well. The tool never does `import ser_tool`, which could pick
    up an unrelated installed package of that name.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    for name in _kernel_names():
        if name[name.index('.'):] not in EXTENSION_SUFFIXES:
            continue
        try:
            spec = spec_from_file_location('ser_tool', os.path.join(here, name))
            if spec is None:
                continue
            module = module_from_spec(spec)
            spec.loader.exec_module(module)
        except ImportError:
            continue
        if hasattr(module, 'prepare_dataset'):
            return module
    return None


_rust = _load_accelerator()

# Target residues per chunk for the vectorized kernel. Bounds the prefix-sum
# arrays (about 4 bytes/word per residue) so even 900 MB inputs stay within
# a modest memory footprint.
_CHUNK_TARGET = 16_000_000


def _scan_naive(sequences: Dict[str, str],
                words: List[str],
                window_size: int,
                min_hit: int, slide_step: int = 1) -> List[Hit]:
    """Reference kernel: explicit sliding window, per-window counting.

    Used when numpy is unavailable and for non-ASCII sequences (whose
    character semantics differ from byte semantics). Occurrences are counted
    with overlaps; slide_step > 1 skips window positions and may miss
    short motifs.
    """
    hits = []
    for name, seq in sequences.items():
        for i in range(0, len(seq) - window_size + 1, slide_step):
            window = seq[i:i + window_size]
            total_matches = 0
            for word in words:
                if not word:
                    continue
                if '.' in word:
                    for j in range(len(window) - len(word) + 1):
                        if matches_pattern(word, window[j:j + len(word)]):
                            total_matches += 1
                elif len(word) == 1:
                    # A single residue cannot overlap itself; count is
                    # equivalent and much faster.
                    total_matches += window.count(word)
                else:
                    # Multi-residue words: count overlapping occurrences.
                    j = window.find(word)
                    while j != -1:
                        total_matches += 1
                        j = window.find(word, j + 1)
            if total_matches >= min_hit:
                hits.append(Hit(name, i, i + window_size, window,
                                window_size, total_matches))
    return hits


def _init_chunk(chunk: List, step: int) -> Dict:
    """Lay one chunk of ASCII sequences into a byte buffer.

    Every sequence start stays congruent to 0 modulo the stride, sequences
    being separated by 0x00 bytes (which match no residue), so stride
    sampling and boundary exclusion are pure mask operations later.
    """
    parts = [None] * (2 * len(chunk))
    offsets = [None] * len(chunk)
    pos = 0
    for i, (name, s) in enumerate(chunk):
        b = s.encode('ascii')
        pad = b'\x00' * (((-len(b) - 1) % step) + 1)
        offsets[i] = (name, pos, len(b))
        parts[2 * i] = b
        parts[2 * i + 1] = pad
        pos += len(b) + len(pad)
    buf = _np.frombuffer(b''.join(parts), dtype=_np.uint8)
    cs_pad = _np.zeros(len(buf) + 1, dtype=_np.int32)
    _np.cumsum(buf == 0, dtype=_np.int32, out=cs_pad[1:])
    starts = _np.fromiter((o for _, o, _ in offsets), dtype=_np.int64)
    lens = _np.fromiter((l for _, _, l in offsets), dtype=_np.int64)
    return {'buf': buf, 'cs_pad': cs_pad, 'starts': starts,
            'ends': starts + lens, 'names': [n for n, _, _ in offsets],
            'seqs': dict(chunk), 'n': len(buf)}


def _scan_chunk(entry: Dict, words: List[str],
                window_size: int, min_hit: int, step: int) -> List[Hit]:
    """Vectorized prefix-sum scan over one chunk for a single config.

    Per word, one boolean array of match start positions is built once and
    its cumulative sum derived; every window's hit count is then a single
    subtraction. A window qualifies iff its count reaches the threshold and
    it contains no 0x00 separator byte (excluding boundary-crossing windows).
    """
    buf = entry['buf']
    n_buf = entry['n']
    nW = n_buf - window_size + 1
    if nW <= 0:
        return []

    total = _np.zeros(nW, dtype=_np.int32)
    for word in words:
        Lw = len(word)
        # a word longer than the window can never match; keeping it would
        # make the prefix-sum slice negative and crash. An empty word would
        # match at every position. Both are skipped, as in the Rust kernel.
        if Lw == 0 or Lw > window_size or n_buf < Lw:
            continue
        ok = _np.ones(n_buf - Lw + 1, dtype=bool)
        for t, c in enumerate(word):
            if c != '.':
                ok &= (buf[t:] == ord(c))[:ok.size]
        cs = _np.zeros(ok.size + 1, dtype=_np.int32)
        _np.cumsum(ok, dtype=_np.int32, out=cs[1:])
        K = window_size - Lw + 1
        total += cs[K:K + nW] - cs[:nW]
        # the prefix-sum array is released here, so only one word's array
        # is alive at a time (matters for many-word tasks on large chunks)
    valid = (entry['cs_pad'][window_size:window_size + nW]
             - entry['cs_pad'][:nW]) == 0
    mask = (total >= min_hit) & valid
    if step > 1:
        mask = mask[::step]
    idx = _np.nonzero(mask)[0]
    if idx.size == 0:
        return []
    g = idx * step                                    # global window starts
    sid = _np.searchsorted(entry['ends'], g, side='right')
    local = g - entry['starts'][sid]
    counts = total[g]

    seq_by_name = entry['seqs']
    names = entry['names']
    out = []
    for k, l, c in zip(sid.tolist(), local.tolist(), counts.tolist()):
        nm = names[k]
        li = int(l)
        s_str = seq_by_name[nm]
        out.append(Hit(nm, li, li + window_size,
                       s_str[li:li + window_size], window_size, int(c)))
    return out


def _scan_numpy(sequences: Dict[str, str], words: List[str],
                window_size: int, min_hit: int, slide_step: int) -> List[Hit]:
    """Chunked driver for the vectorized kernel."""
    step = max(1, slide_step)
    hits: List[Hit] = []
    chunk: List = []
    clen = 0
    for name, s in sequences.items():
        if not s.isascii():
            # byte semantics differ from character semantics here; keep the
            # reference kernel so results match the documented behaviour
            hits.extend(_scan_naive({name: s}, words, window_size, min_hit,
                                    slide_step))
            continue
        chunk.append((name, s))
        clen += len(s) + step + 2
        if clen >= _CHUNK_TARGET:
            hits.extend(_scan_chunk(_init_chunk(chunk, step), words, window_size, min_hit, step))
            chunk, clen = [], 0
    if chunk:
        hits.extend(_scan_chunk(_init_chunk(chunk, step), words, window_size, min_hit, step))
    return hits


_RUST_STATE = {'token': None, 'nonascii': [], 'sequences': None,
               'total': -1, 'step': None, 'words': None}


def _scan_rust(sequences: Dict[str, str], words: List[str],
               window_size: int, min_hit: int, slide_step: int) -> List[Hit]:
    """Compiled-accelerator path (optional ser_tool module).

    Prepares the dataset once per sequences dict, then each (window,
    threshold) config scans the prepared chunks in parallel. A different
    sequences dict (or changed size) triggers a fresh prepare_dataset; the
    previous dataset is released with forget_dataset. Non-ASCII sequences
    keep the reference kernel with character semantics.
    """
    total = sum(len(s) for s in sequences.values())
    step = max(1, slide_step)
    if (_RUST_STATE['token'] is None
            or _RUST_STATE['sequences'] is not sequences
            or _RUST_STATE['total'] != total
            or _RUST_STATE['step'] != step):
        old = _RUST_STATE['token']
        if old is not None and hasattr(_rust, 'forget_dataset'):
            try:
                _rust.forget_dataset(old)
            except Exception:
                pass
        ascii_seqs = {n: s for n, s in sequences.items() if s.isascii()}
        _RUST_STATE['nonascii'] = [(n, s) for n, s in sequences.items()
                                   if not s.isascii()]
        token = uuid.uuid4().hex
        _rust.prepare_dataset(token, ascii_seqs, max(1, slide_step))
        _RUST_STATE['token'] = token
        _RUST_STATE['sequences'] = sequences
        _RUST_STATE['total'] = total
        _RUST_STATE['step'] = step
        _RUST_STATE['words'] = None
    word_sig = tuple(words)
    if _RUST_STATE['words'] != word_sig:
        # a new word set: drop the per-word prefix-sum caches of the old
        # task so repeated single-letter tasks do not accumulate memory
        if hasattr(_rust, 'clear_word_cache'):
            try:
                _rust.clear_word_cache(_RUST_STATE['token'])
            except Exception:
                pass
        _RUST_STATE['words'] = word_sig
    hits = list(_rust.scan_config(_RUST_STATE['token'], list(words),
                                  window_size, min_hit, max(1, slide_step)))
    for name, s in _RUST_STATE['nonascii']:
        hits.extend(_scan_naive({name: s}, words, window_size, min_hit,
                                slide_step))
    return hits


def scan_sequences_batch(sequences: Dict[str, str],
                         words: List[str],
                         window_size: int,
                         min_hit: int,
                         slide_step: int = 1) -> List[Hit]:
    """Scan all sequences for windows reaching the total hit threshold.

    Occurrences are counted with overlaps. Uses the compiled accelerator
    (same prefix-sum algorithm, multithreaded) when the kernel shipped in
    scripts/ loads, the vectorized prefix-sum kernel when numpy is available
    (ASCII sequences), and the plain-Python kernel otherwise. Note that
    slide_step > 1 skips window positions and may miss short motifs.
    """
    # all kernels align their sampled positions to the same offset, so the
    # compiled accelerator serves every stride (verified against numpy and
    # pure Python for step 1..5)
    if _rust is not None and hasattr(_rust, 'prepare_dataset'):
        return _scan_rust(sequences, words, window_size, min_hit, slide_step)
    if _np is None:
        return _scan_naive(sequences, words, window_size, min_hit, slide_step)
    return _scan_numpy(sequences, words, window_size, min_hit, slide_step)


def main(argv=None):
    total_start = time.time()
    parser = argparse.ArgumentParser(
        description="SERtool - detection of Sequence-Enriched Regions (SER)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=dedent("""\
            PATTERN formats:
              X,Y   independent scan (D,E -> poly-D and poly-E)
              XY    motif (DE -> DEDEDE)
              X-Y   same class (D-E -> DDDEEDE)
              .X    wildcard (.E -> any-E)

            outputs:  Excel report  ->  <output dir>/<input base>_<PATTERN>.xlsx
                      run log       ->  ./logs/log_<tasks>_<timestamp>.txt

            Several comma-separated patterns can be scanned in one run,
            e.g. DE-CD,TG-CA. See README.md for threshold guidance, the
            Score formula and column documentation."""))
    parser.add_argument('tasks', type=str,
                        help="PATTERN(s), comma-separated, e.g. DE-CD,TG-CA")
    parser.add_argument('--input', type=str, required=True,
                        help="FASTA input file (required)")
    parser.add_argument('--start', type=int, default=None,
                        help="Start window size (default: the smaller window "
                             "of the formula calibration points; 20 otherwise)")
    parser.add_argument('--end', type=int, default=None,
                        help="End window size (default: the larger window "
                             "of the formula calibration points; 100 otherwise)")
    parser.add_argument('--step', type=int, default=1,
                        help="Sliding stride: how many residues the window moves right")
    parser.add_argument('--wstep', type=int, default=1,
                        help="Step size for window size increment")
    parser.add_argument('--output', type=str, default='./Result/scan',
                        help="Output directory (default: ./Result/scan)")
    parser.add_argument('--point', nargs='+', type=int,
                        help="Calibration points: H1 W1 [H2 W2] for formula, "
                             "or H-W pairs for fix (formula/fix modes only)")
    parser.add_argument('--score', type=float, default=None,
                        help="Score mode threshold S (same as --mode score S): threshold model "
                             "window = 2*L*hit - S (L = pattern length; "
                             "default: 10). Higher S is stricter; negative S is "
                             "more permissive than the zero-score line")
    parser.add_argument('--ratio', type=float, default=None,
                        help="Proportion mode ratio N (same as --mode proportion N), "
                             "0 < N <= 1: threshold model "
                             "hit >= N * window, i.e. matches must fill at least "
                             "the N-th part of the window; N=1 is full occupancy "
                             "(default: 1)")
    parser.add_argument('--mode', nargs='+', default=['formula'],
                        metavar=('STR', 'N'),
                        help="Scanning mode: formula (default), fix, or score N / "
                             "proportion N with the score threshold or proportion "
                             "ratio given directly after the mode")

    args = parser.parse_args(argv)

    # --mode score N / --mode proportion N: the value may follow the mode
    # directly; it is the same as --score N / --ratio N.
    mode_args = list(args.mode)
    if len(mode_args) > 2:
        sys.exit("Error: --mode takes a mode and at most one value, "
                 f"got {' '.join(mode_args)}")
    args.mode = mode_args[0]
    if args.mode not in ('formula', 'fix', 'score', 'proportion'):
        sys.exit(f"Error: unknown --mode '{args.mode}' (choose from formula, "
                 "fix, score, proportion)")
    if len(mode_args) == 2:
        if args.mode not in ('score', 'proportion'):
            sys.exit(f"Error: --mode {args.mode} takes no value "
                     f"(got '{mode_args[1]}')")
        try:
            mode_number = float(mode_args[1])
        except ValueError:
            sys.exit(f"Error: --mode {args.mode} value must be a number, "
                     f"got '{mode_args[1]}'")
        option = 'score' if args.mode == 'score' else 'ratio'
        if getattr(args, option) is not None:
            sys.exit(f"Error: give the value either as --mode {args.mode} N "
                     f"or as --{option} N, not both")
        setattr(args, option, mode_number)

    if not os.path.exists(args.input):
        sys.exit(f"Error: input file not found: {args.input}")

    try:
        points = parse_points(args.mode, args.point)
    except ValueError as e:
        sys.exit(f"Error: {e}")
    if args.mode == 'formula':
        # validate the calibration points up front so a bad model (e.g. a
        # negative slope) fails with a clean error, not inside the scan
        try:
            calculate_k_b(points[0], points[1],
                          points[2] if len(points) == 4 else None,
                          points[3] if len(points) == 4 else None)
        except ValueError as e:
            sys.exit(f"Error: {e}")
    if args.mode == 'score':
        mode_value = args.score if args.score is not None else 10.0
        if not math.isfinite(mode_value):
            sys.exit("Error: the score threshold must be a finite number")
    elif args.mode == 'proportion':
        mode_value = args.ratio if args.ratio is not None else 1.0
        if not 0 < mode_value <= 1:
            sys.exit("Error: the proportion value must be > 0 and <= 1")
    else:
        mode_value = None

    # Sweep range defaults: in formula mode they are derived from the
    # calibration windows (the smaller/larger of the two point windows,
    # or the single point's window); other modes keep 20-100. Explicit
    # --start/--end always win; if only one is given, the other falls
    # back to its classic default.
    if args.mode == 'formula':
        if len(points) == 4:
            d_start, d_end = sorted((points[1], points[3]))
        else:
            d_start = d_end = points[1]
    else:
        d_start, d_end = 20, 100
    start = args.start if args.start is not None else (d_start if args.end is None else 20)
    end = args.end if args.end is not None else (d_end if args.start is None else 100)

    if start < 1:
        sys.exit("Error: --start must be >= 1")
    if end < start:
        sys.exit("Error: --end must be >= --start")
    if args.step < 1 or args.wstep < 1:
        sys.exit("Error: --step and --wstep must be >= 1")
    os.makedirs(args.output, exist_ok=True)

    logger, log_file = setup_logger(args.tasks)
    logger.info("=" * 60)
    logger.info("FULL PROCESS STARTED (SERtool)")
    logger.info(f"Input: {args.input}")
    logger.info(f"Tasks: {args.tasks}")
    if args.mode == 'fix':
        logger.info("Window Range: from --point pairs (fix mode; "
                    "--start/--end ignored)")
    else:
        logger.info(f"Window Range: {start}-{end} "
                    f"(wstep={args.wstep}, slide step={args.step})")
    value_info = (f"score threshold S={mode_value}" if args.mode == 'score'
                  else f"ratio N={mode_value}" if args.mode == 'proportion'
                  else f"Points: {points}")
    logger.info(f"Mode: {args.mode}, {value_info}")
    logger.info(f"Output Directory: {args.output}")
    use_rust = _rust is not None
    if use_rust:
        engine = f"Rust kernel ({os.path.basename(_rust.__file__)})"
    elif _np is not None:
        found = ', '.join(_kernel_names())
        engine = ('numpy (Rust kernel %s is not loadable by this Python %d.%d)'
                  % (found, *sys.version_info[:2]) if found
                  else 'numpy (no Rust kernel file in scripts/)')
    else:
        engine = 'pure Python (Rust kernel and numpy not available)'
    logger.info(f"Scan engine: {engine}")
    logger.info("-" * 50)
    if args.point is None and args.mode == 'formula':
        logger.warning(f"Using default calibration points: {points}")
    if args.score is None and args.mode == 'score':
        logger.warning(f"Using default score threshold: {mode_value}")
    if args.ratio is None and args.mode == 'proportion':
        logger.warning(f"Using default proportion factor: {mode_value}")
    if args.step > 1:
        logger.warning(f"slide step={args.step}: window positions are skipped, "
                       "short motifs may be missed")

    tasks = [t.strip() for t in args.tasks.split(',') if t.strip()]
    if not tasks:
        sys.exit("Error: no valid PATTERN given")
    for task in tasks:
        ws = list(dict.fromkeys(
            w.strip() for w in task.split('-') if w.strip()))
        if not ws:
            sys.exit(f"Error: no valid pattern in task '{task}'")
        bad = [w for w in ws if not re.fullmatch(r'[A-Za-z.]+', w)]
        if bad:
            sys.exit("Error: pattern words may contain only ASCII letters and "
                     f"'.' wildcards (use '-' between equivalent words): {task}")
        if len({len(w) for w in ws}) > 1:
            sys.exit("Error: all words in a task must have the same length: "
                     f"{task}")
    cprint(f"\nStarting {len(tasks)} task(s)...", 'warn')
    try:
        sequences = load_sequences(args.input, logger)
    except ValueError as e:
        sys.exit(f"Error: {e}")
    def make_scan(seqs):
        return partial(scan_sequences_batch, seqs, slide_step=args.step)

    scan = make_scan(sequences)

    results = []
    for task in tasks:
        logger.info("\n" + "-" * 50)
        try:
            results.append(run_task(sequences, task, start, end, args.wstep,
                                    args.mode, points, args.output, args.input,
                                    scan, logger, log_file,
                                    mode_value=mode_value,
                                    scan_factory=make_scan))
        except ValueError as e:
            sys.exit(f"Error: {e}")

    total_duration = time.time() - total_start

    logger.info("\n" + "=" * 60)
    logger.info("ALL TASKS COMPLETED")
    logger.info(f"Total Duration: {total_duration:.2f}s")
    logger.info(f"Results saved in: {args.output}")
    for r in results:
        logger.info(f"Task: {r['task']} | Items: {r['genes_found']} | "
                    f"Time: {r['time']:.2f}s")
    logger.info(f"Full log saved to: {log_file}")
    logger.info("=" * 60)

    cprint("Summary:", 'warn')
    if results:
        task_w = max([len(r['task']) for r in results] + [4])
        gene_w = max([len(str(r['genes_found'])) for r in results] + [5])
        cprint(f"  {'Task':<{task_w}}  {'Genes':>{gene_w}}   Time (s)", 'white')
        cprint(f"  {'-' * task_w}  {'-' * gene_w}  --------", 'dim')
        for r in results:
            cprint(f"  {r['task']:<{task_w}}  {r['genes_found']:>{gene_w}}   "
                   f"{r['time']:>8.2f}", 'success')
    cprint(f"Full log saved to: {log_file}", 'white')


if __name__ == "__main__":
    sys.exit(main())
