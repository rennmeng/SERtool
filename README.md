# SERtool

Detection of Sequence-Enriched Regions (SER) in Proteins and Nucleic Acids, plus an HGVS frameshift annotation pipeline.

Powered by a vectorized prefix-sum kernel (numpy) that keeps datasets with tens of millions of residues in the seconds range.

**Requires Python 3.8 or higher** (Python 2 is not supported). numpy is recommended; without it the tool automatically falls back to a plain-Python kernel with identical results.

## Installation
```bash
git clone https://github.com/rennmeng/SERtool
cd SERtool
pip install -r requirements.txt
```
Any Python 3.8 or higher works. To get the compiled Rust kernel, use Python 3.8 (for example `conda create -n sertool python=3.8`); other versions use the numpy kernel.

## Usage

The single entry point `sertool.py` dispatches to subcommands (`scan` is the default when no subcommand is given):

```bash
python sertool.py scan PATTERN --input FILE [options]     # SER detection
python sertool.py nmdfs HGVS [options]                      # HGVS annotation pipeline
python sertool.py PATTERN --input FILE [options]          # "scan" is the default
```

### Subcommand: scan (SER detection)
```bash
python sertool.py scan PATTERN --input FILE [--start INT] [--end INT] [--step INT] [--wstep INT] [--mode formula | fix | score [N] | proportion [N]] [--point INT INT [INT INT]]
```
Several comma-separated patterns can be scanned in one run, e.g. `DE-CD,TG-CA`.

#### PATTERN formats<br>
&nbsp;&nbsp;<code>X,Y</code>&nbsp;&nbsp;&nbsp;: Independent scan (e.g., <code>D,E</code> → poly-D and poly-E)<br>
&nbsp;&nbsp;<code>XY</code>&nbsp;&nbsp;&nbsp;&nbsp;: Motif (e.g., <code>DE</code> → DEDEDE)<br>
&nbsp;&nbsp;<code>X-Y</code>&nbsp;&nbsp;&nbsp;: Same class (e.g., <code>D-E</code> → DDDEEDE)<br>
&nbsp;&nbsp;<code>.X</code>&nbsp;&nbsp;&nbsp;&nbsp;: Wildcard (e.g., <code>.E</code> → any-E)

#### Arguments
`PATTERN`  
&nbsp;&nbsp;One or more comma-separated patterns (see PATTERN formats above).  
`--input FILE`  
&nbsp;&nbsp;Input FASTA file (required).  
`--start INT`  
&nbsp;&nbsp;Start window size. Default: derived from the formula calibration windows — the smaller of the two point windows (or the single point's window). Falls back to 20 for other modes or when only one of `--start`/`--end` is given. Explicitly provided values always take precedence.  
`--end INT`  
&nbsp;&nbsp;End window size. Default: derived from the formula calibration windows — the larger of the two point windows. Falls back to 100 for other modes or when only one of `--start`/`--end` is given. Explicitly provided values always take precedence.  
`--step INT`  
&nbsp;&nbsp;Sliding stride: how many residues the window advances (default: 1). Larger values are faster but may miss short motifs.  
`--wstep INT`  
&nbsp;&nbsp;Step size for the window size increment (default: 1)  
`--output DIR`  
&nbsp;&nbsp;Directory for the Excel reports (default: `./Result`)  
`--mode STR [N]`  
&nbsp;&nbsp;Scanning mode (Options: formula (default), fix, score, proportion; see "Choosing thresholds" below). In score and proportion mode the value may follow the mode directly: `--mode score 10` and `--mode proportion 1`.  
`--point x1 y1 [x2 y2]`  
&nbsp;&nbsp;Calibration points as (hit, window) pairs: "a window of this size must contain at least this many matches". Used by formula and fix modes only.  
&nbsp;&nbsp;Example: 18 20 30 50 → linear model from (hit=18, window=20) to (hit=30, window=50)  
&nbsp;&nbsp;One point (e.g. 30 50) → proportional model through the origin.  
&nbsp;&nbsp;In `formula` mode, if omitted, the default points `18 20 30 50` are used.  
`--score N`  
&nbsp;&nbsp;Score mode offset (default: 10), the same as `--mode score N`. Sets the threshold model `window = 2·L·hit + N` directly, where L is the pattern length. Positive values are more permissive than the zero-score line, negative values are stricter.  
`--ratio N`  
&nbsp;&nbsp;Proportion mode ratio (default: 1; must be > 0 and <= 1), the same as `--mode proportion N`. Matches must fill at least the N-th part of the window (`hit ≥ N·window`); N=1 means every residue of the window matches.  

#### Choosing thresholds
Four modes define which windows qualify; all sweep window sizes from `--start` to `--end` (step `--wstep`) except fix:

- **formula** sweeps window sizes and converts each size into a total hit threshold with the linear model `window = k·hit + b` fitted from the `--point` calibration pairs: two points give an affine model with intercept, one point gives a proportional model `window = k·hit` through the origin.
- **fix** scans exactly the (hit, window) pairs you pass and ignores `--start/--end/--wstep` (example 5).
- **score** is the affine special form with a fixed slope: you give the intercept directly (`--mode score N`) and the model is `window = 2·L·hit + N`, using the same slope as the Score column below (example 7).
- **proportion** is the proportional special form through the origin, given as a share: you pass the fraction of the window that must be matches (`--mode proportion N`, 0 < N ≤ 1) and the model is `hit ≥ N·window`; N=1 is full occupancy (example 8).

Rules of thumb: a pattern of length L gives about window/L overlapping matches at full occupancy, so N = 1/L is full density for a length-L pattern and N=1 for a single-residue pattern. A threshold that is too strict returns an empty report; one that is too loose matches most sequences. Start loose and tighten until the report focuses on the regions you care about.

#### Scan examples
Runnable versions of all examples live in [`example/`](example) (`python example/run_scan_examples.py`).

1. Independent scan for 20 amino acids:
```bash
python sertool.py scan A,C,D,E,F,G,H,I,K,L,M,N,P,Q,R,S,T,V,W,Y --input example/test_protein.fasta --point 18 20 30 50
```

2. Motif DE analysis (windows of 20-50 residues, hit ≥ (window+10)/6 DE matches):
```bash
python sertool.py scan DE --input example/test_protein.fasta --point 5 20 10 50
```

3. Same class D-E analysis:
```bash
python sertool.py scan D-E --input example/test_protein.fasta --point 18 20 30 50
```

4. Wildcard: all S-X-R motifs (e.g., SAR, SSR)
```bash
python sertool.py scan S.R --input example/test_protein.fasta --point 3 20 6 50
```

5. Fixed mode: find regions with at least 30 hits in 50aa
```bash
python sertool.py scan E --input example/test_protein.fasta --mode fix --point 30 50
```

6. Nucleic acids work the same way; the tool is alphabet-agnostic. Here, fixed 16-nt windows containing at least 8 overlapping `AT` matches find the AT-repeat region in the small demo file:
```bash
python sertool.py scan AT --input example/test_dna.fasta --mode fix --point 8 16
```

7. Score mode: the offset-model special form. Instead of two calibration points, give the offset directly; the slope is fixed at 2·L (L = pattern length). With pattern E (L=1), `--mode score 10` means `window = 2×hit + 10`:
```bash
python sertool.py scan E --input example/test_protein.fasta --start 15 --mode score 10
```

8. Proportion mode: matches must fill at least the given share of the window (`hit ≥ N·window`). `--mode proportion 1` requires every residue of the window to match, the same threshold as `--start 10 --point 20 20 30 30`, so the two commands produce identical results:
```bash
python sertool.py scan E --input example/test_protein.fasta --start 10 --mode proportion 1
```

#### Scan output
Each run writes
- one Excel report per task: `<output dir>/<input base>_<PATTERN>.xlsx` (default output dir: `./Result`), and
- a timestamped run log: `./logs/log_<tasks>_<timestamp>.txt`.

##### Report columns
| Column | Meaning |
|---|---|
| Item titles | FASTA description (header line) of the sequence |
| Sequence | the full input sequence |
| Matched Windows | the matched windows merged into maximal contiguous regions: windows that overlap or touch form one region, listed as `start-end:sequence` (1-based, inclusive). If the listing would exceed Excel's 32,767-character cell limit, it is cut and ends with `(+N more regions not shown)`; a warning is logged |
| Configurations | the distinct (window, hit) configurations that produced matches, as `(W…,H…)` |
| Max Diff Info | the best sub-window of every region that reaches the Score, as `[start-end] +score:sequence` |
| Score | the highest sub-window score among the regions (see below) |

##### How the Score is computed
Each region listed under Matched Windows is searched for its **best sub-window**: the contiguous stretch inside the region with the highest score. The score measures how close a stretch is to a perfect all-match reference, residue by residue: **+1 for every residue covered by a match, −1 for every uncovered residue**. Equivalently, scan the stretch left to right adding +1 on a match and −1 on a mismatch; the score is the total. For example, `EE DD EEEE D EEEEEE D EEEEEEEEE` (25 residues, 21 matches) counts `1 2 1 0 1 2 3 4 3 4 5 6 7 8 9 8 9 10 … 17` → **Score = 17**.

For arbitrary pattern lengths the score of a stretch is computed in closed form:

**score = 2·L·H − W − D·W**

- **L**: pattern length (e.g. 2 for `DE`)
- **H**: matches inside the stretch. Matches are counted **with overlaps**: the run `EEEEEEE` contains 6 `EE` matches
- **W**: length of the stretch
- **D**: number of `.` wildcards in the pattern

For length-1 patterns (the poly-X case illustrated above) this reduces exactly to the per-residue counter: 2·H − W = matches − mismatches, and the best sub-window is the stretch with its unmatched flanks removed. For length-L patterns each match contributes its L covered residues (+2L per match, with the −1-per-residue cost folded in). Wildcards charge an extra −1 per stretch residue. When a stretch is exactly filled by non-overlapping matches (W = L·H), this nets **+L per match**, i.e. +2 per match for a 2-residue motif.

The **Score** of a sequence is the highest sub-window score among its regions, and **Max Diff Info** lists the best sub-window of every region that reaches it. Because windows that overlap or touch are joined before scoring, an enriched stretch longer than a single window is scored as a whole instead of window by window. Sub-window boundaries fall wherever the score is highest, so flanking residues are dropped when they lower the score and kept when they raise it.

Worked example: the window `EEEEEEEGSPQEEEEEEEEE` (W=20) with pattern `EE` contains two E-runs with 6 + 8 = **14 overlapping matches** (H=14), no wildcards. Dropping a flank residue would cost a match (−4) and save only one residue (+1), so the whole window is its own best sub-window:
score = 2·2·14 − 20 = **+36**. Note that overlapping matches credit shared residues once per match they participate in, so a long homogeneous run scores higher than the same number of scattered matches; this is by design.

Merging example (pattern `E`): in `QQQQEEEEEEEQ`, the matched windows `1-10` and `2-11` overlap, so they form the region `1-11` `QQQQEEEEEEE`. Its best sub-window is `[5-11] EEEEEEE` with 7 E residues, which scores 2·7 − 7 = **+7**; window by window, the best score would be +6.

### Subcommand: nmdfs (HGVS frameshift annotation)
```bash
python sertool.py nmdfs HGVS [HGVS ...] [--input FILE] [--output DIR] [--download] [--gtf FILE --fasta FILE] [--data-dir DIR] [--verbose] [--force-reparse] [--cache-dir DIR]
```
An offline pipeline: parses the transcript structure from a GTF file and the genome from an indexed FASTA (pyfaidx), splices exons in silico, applies the HGVS variant to the CDS+3'UTR sequence, re-translates and classifies the NMD effect locally. No network access needed at run time.

**Input**: one or more HGVS strings as positional arguments and/or a file of HGVS entries (one per line, `#` for comments) passed with `--input FILE`.
```bash
python sertool.py nmdfs "NM_007294.4:c.5266dup"
python sertool.py nmdfs "NM_007294.4:c.5266dup" "NM_000546.5:c.743G>A"
python sertool.py nmdfs --input example/hgvs_list.txt
```

**Output**: `--output DIR` (default `./Result`) creates one subfolder per query named after the query, holding `<query>.json` (characters not allowed in file names are replaced with `_`, e.g. `NM_000546.5:c.743G>A` -> `NM_000546.5_c.743G_A/`):
```
./Result/
  NM_007294.4_c.5266dup/NM_007294.4_c.5266dup.json
```
For a single query you may also pass a file path directly: `--output out.json`.

**Reference data (auto-managed inside the package)**
- Stored in the package's own `data/` directory - the tool never reads from folders outside its installation.
- On first use the tool detects whether the needed reference files are present:
  - `NM_*`/`NR_*` transcripts -> **RefSeq GRCh38.p14** (GCF_000001405.40, from NCBI)
  - everything else -> **GENCODE v49 GRCh38 primary assembly** (from EBI)
- If they are missing, it asks whether to download them automatically (~1 GB from the official GENCODE/NCBI sources). Download once and they are reused for all future runs.
- `--download` skips the question; `--data-dir` stores them elsewhere; `--gtf FILE --fasta FILE` (both together) points at files you already have.
- The first conversion of a new GTF builds a pickle cache stored next to the reference FASTA (`<fasta_dir>/.cache`, overridable with `--cache-dir`); later conversions load instantly.
- Requires the python package `pyfaidx`.

**JSON output fields**: `input_hgvs`, `gene_name`, `hgvsc`, `hgvsp` (protein change in HGVS p. notation), `vcf_info` (chromosome/position/ref/alt derived from the reference), `wildtype_cds`, `wildtype_protein`, `mutant_cds`, `mutant_protein`, `nmder`.

**nmder values**: `NMDER1` (PTC within first 50 aa), `NMDER2` (PTC >400nt from the next splice site), `NMDER3` (PTC in the last exon or last 50nt of the penultimate exon), `NMD_target` (NMD-sensitive), `Express` (no frameshift / no PTC).

Runnable examples live in [`example/`](example) (`python example/run_nmd_examples.py [--download]`; HGVS sample list in `example/hgvs_list.txt`).

## Repository structure
```
sertool.py            unified entry point (subcommands: scan [default], nmdfs)
scripts/scan.py       SER detection CLI
scripts/nmdframeshift.py  HGVS annotation pipeline (offline GTF/FASTA mode)
scripts/NMDFrameshift.pm  VEP plugin for the same annotation (VCF input via VEP)
scripts/ser_common.py shared library (threshold model, scanning driver, Excel export)
scripts/ser_tool.*.so  optional compiled scan kernel for CPython 3.8 (Linux x86-64)
scripts/rust/         source of the compiled kernel
example/              runnable examples (run_scan_examples.py, run_nmd_examples.py),
                      HGVS sample list (hgvs_list.txt) and example inputs
                      (test_protein.fasta, test_dna.fasta)
```

## Dataset
We generated a dataset of HGVS frameshift sequences and developed a web-based tool for analysis, both of which are available at https://www.sertool.net.<br>
The dataset was processed, filtered, and standardized to construct a comprehensive collection of mutation sequences for downstream analysis of repetitive motifs and functional impact assessment. VCF files were obtained by August 2, 2025.

## About This Tool
https://www.sertool.net<br>https://bio.tools/sertool<br>
Scanning uses a vectorized prefix-sum kernel (numpy): datasets with tens of millions of residues are scanned in seconds. numpy is optional; without it the tool automatically falls back to a plain-Python kernel with identical results. With Python 3.8 on Linux x86-64 the compiled scan kernel shipped in `scripts/` (built from `scripts/rust/`, no Rust installation needed) is used instead; other Python versions run the numpy kernel with identical results. The engine in use is reported at the start of each run. The sliding stride (`--step`) trades speed for coverage: larger values are faster but may miss short motifs.<br>
Example usage: `python sertool.py scan D-E --input example/test_protein.fasta --point 18 20 30 50`<br>
Contact Us: rennmeng@smail.nju.edu.cn

## License
Released under the [MIT License](LICENSE).
