# SERtool

Detection of Sequence-Enriched Regions (SER) in protein and nucleic-acid sequences, and an offline HGVS frameshift annotation pipeline.

SERtool scans a set of sequences for windows enriched in a motif (single residues, motifs, same-class residue groups, or wildcard patterns), merges the hits into maximal contiguous regions, and reports the exact best-scoring sub-window of every region together with an NMD classification pipeline for frameshift variants (`nmdfs`). Both subcommands are driven by one command-line entry point:

| Subcommand | Purpose |
|---|---|
| `scan` (default) | SER detection in protein or nucleic-acid FASTA input; Excel report |
| `nmdfs` | HGVS → NMD classification; per-query JSON report |

A web implementation of the scan pipeline is available at https://www.sertool.net.

## Installation

```bash
git clone https://github.com/rennmeng/SERtool
cd SERtool
pip install -r requirements.txt
```

Requirements: Python 3.8 or higher. `pip install -r requirements.txt` installs all dependencies (numpy, openpyxl, biopython, tqdm, pyfaidx).

Any Python ≥ 3.8 produces identical results, with no difference in commands or output: on Linux x86-64 with Python 3.8 a compiled scan kernel shipped in `scripts/` is used automatically, otherwise a numpy kernel; the engine in use is reported at the start of each run.

## Usage

```
python sertool.py scan PATTERN --input FILE [options]      # SER detection (default)
python sertool.py nmdfs HGVS [HGVS ...] [options]          # frameshift annotation
```

### Subcommand: scan (SER detection)

```bash
python sertool.py scan PATTERN --input FILE [--start INT] [--end INT] [--step INT] [--wstep INT] [--mode formula | fix | score [N] | proportion [N]] [--point INT INT [INT INT]]
```

Several comma-separated patterns can be scanned in one run, e.g. `DE-CD,TG-CA`.

#### PATTERN formats

| Format | Meaning | Example |
|---|---|---|
| `X,Y` | independent scan of each pattern | `D,E` → poly-D and poly-E |
| `XY` | motif | `DE` → DEDEDE |
| `X-Y` | same amino-acid class | `D-E` → DDDEEDE |
| `.X` | wildcard; `.` matches exactly one residue letter at that position (never a gap or skip) and may sit anywhere in the pattern | `.E` → any-E; `S.R` → S-any-R |

Wildcard `.` consumes one residue character per position. It does not skip a position or match a gap, so input sequences may contain only ASCII letters `A-Z`/`a-z` (lowercase is uppercased on load); gaps (`-`), `*`, digits, whitespace inside sequences and punctuation are rejected. Pattern words may contain only ASCII letters and `.`; words separated by `-` must have the same length, while their wildcard positions may differ. Equivalent words are counted independently: a substring matching two words in the same task contributes two matches.

#### Arguments

| Option | Meaning |
|---|---|
| `PATTERN` | one or more comma-separated patterns (see above) |
| `--input FILE` | input FASTA file (required); residues must be ASCII letters (lowercase is uppercased on load, so soft-masked input matches the same patterns); gaps and other symbols are rejected |
| `--start INT` | first window size. Default: derived from the formula calibration windows (the smaller of the two point windows, or the single point's window); 20 for other modes |
| `--end INT` | last window size. Default: derived like `--start` (the larger point window); 100 for other modes |
| `--step INT` | sliding stride in residues (default 1). Larger values are faster but may miss short motifs |
| `--wstep INT` | step for the window-size increment (default 1) |
| `--output DIR` | directory for the Excel reports (default `./Result/scan`) |
| `--mode STR [N]` | threshold model: `formula` (default), `fix`, `score [N]`, `proportion [N]`; see *Choosing thresholds*. In `score`/`proportion` mode the value may follow the mode directly |
| `--point x1 y1 [x2 y2]` | calibration points as (hit, window) pairs; `formula` and `fix` modes only. Two points fit an affine model, one point a proportional model through the origin. Default in `formula` mode: `18 20 30 50` |
| `--score N` | score-mode threshold, equivalent to `--mode score N` (default 10; higher is stricter) |
| `--ratio N` | proportion-mode ratio, equivalent to `--mode proportion N` (default 1; 0 < N ≤ 1) |

#### Choosing thresholds

All modes except `fix` define thresholds for every window size from `--start` to `--end` (step `--wstep`); a window qualifies if its number of motif matches (overlaps included) reaches the model's threshold. To save scan time a max-window coverage strategy scans only the largest window for each hit threshold over the full dataset; sequences with hits are then re-scanned with all window/hit configurations so the reports include matches from every configuration (`fix` mode keeps every pair).

- **formula**: linear model `window = k·hit + b` fitted from the `--point` pairs.
- **fix**: scans exactly the (hit, window) pairs given (no max-window reduction); `--start/--end/--wstep` are ignored.
- **score**: affine special form with the Score-column slope: `window = 2·L·hit − score`, where L is the pattern length and `score` is the Score threshold (default 10; higher is stricter). The resulting `hit` threshold is `ceil((window + score) / (2·L))`, i.e. the smallest hit count whose window satisfies `2·L·H − W ≥ score`.
- **proportion**: proportional special form given as the share of the window that must be matches: `hit ≥ N·window` (thresholds rounded up to whole hits); `N = 1` is full occupancy.

Rules of thumb: a pattern of length L gives about window/L overlapping matches at full occupancy, so `N = 1/L` is full density for a length-L pattern and `N = 1` for a single-residue pattern. A threshold that is too strict returns an empty report; start loose and tighten until the report focuses on the regions of interest.

#### Examples

1. Independent scan for 20 amino acids:
```bash
python sertool.py scan A,C,D,E,F,G,H,I,K,L,M,N,P,Q,R,S,T,V,W,Y --input example/test_protein.fasta --point 18 20 30 50
```
2. Motif DE analysis (windows of 20-50 residues, hit ≥ (window+10)/6):
```bash
python sertool.py scan DE --input example/test_protein.fasta --point 5 20 10 50
```
3. Same-class D-E analysis:
```bash
python sertool.py scan D-E --input example/test_protein.fasta --point 18 20 30 50
```
4. Wildcard: all S-X-R motifs (e.g., SAR, SSR):
```bash
python sertool.py scan S.R --input example/test_protein.fasta --point 3 20 6 50
```
5. Fixed mode: at least 30 hits in a 50-residue window:
```bash
python sertool.py scan E --input example/test_protein.fasta --mode fix --point 30 50
```
6. Nucleic acids work the same way; the tool is alphabet-agnostic. Fixed 16-nt windows containing at least 8 overlapping `AT` matches find the AT-repeat region in the demo file:
```bash
python sertool.py scan AT --input example/test_dna.fasta --mode fix --point 8 16
```
7. Score mode: with pattern E (L = 1), `--mode score 10` means `window = 2×hit − 10` (higher score is stricter):
```bash
python sertool.py scan E --input example/test_protein.fasta --start 15 --mode score 10
```
8. Proportion mode: `--mode proportion 1` requires every residue of the window to match, the same threshold as `--start 10 --point 20 20 30 30`:
```bash
python sertool.py scan E --input example/test_protein.fasta --start 10 --mode proportion 1
```

Runnable versions of all examples live in [`example/`](example) (`python example/run_scan_examples.py`).

#### Output

Each run writes one Excel report per task (`<output dir>/<input base>_<PATTERN>.xlsx`) and a timestamped log (`./logs/log_<tasks>_<timestamp>.txt`). The report columns:

| Column | Meaning |
|---|---|
| Item titles | FASTA description (header line) of the sequence |
| Sequence | the input sequence (cells longer than Excel's 32,767-character limit are clipped and end with `…[truncated]`; a warning counts the clipped cells) |
| Matched Windows | matched windows merged into maximal contiguous regions, listed as `start-end:sequence` (1-based, inclusive). If a listing exceeds Excel's 32,767-character cell limit it ends with `… (+N more regions not shown)`; a warning is logged |
| Configurations | the threshold configurations that produced matches, as `(H…,W…)` |
| Max Diff Info | the best sub-window of every region that reaches the Score, as `[start-end] +score: sequence` |
| Score | the highest sub-window score among the regions (see below) |

##### How the Score is computed

Every region listed under Matched Windows is searched for its **best sub-window**: the contiguous stretch inside the region with the highest score. The score measures how close a stretch is to a perfect all-match reference, residue by residue: **+1 for every residue covered by a match, −1 for every uncovered residue**. For arbitrary pattern lengths it is computed in closed form:

**score = 2·L·H − W**

- **L**: pattern length (e.g. 2 for `DE`)
- **H**: matches fully inside the stretch, counted with overlaps (`EEEEEEE` contains 6 `EE` matches)
- **W**: stretch length

For length-1 patterns this reduces to the per-residue counter (2·H − W = matches − mismatches). When a stretch is exactly filled by non-overlapping matches (W = L·H), the score nets **+L per match**. The score-mode threshold `window = 2·L·hit − score` is the boundary `2·L·H − W = score`.

Wildcard `.` matches one residue letter per position and is counted in both L and H with the same weight as a fixed residue; no additional wildcard penalty is applied. For example, pattern `H.K` (L = 3) on the 3-residue stretch `HAK` has W = 3, H = 1 and scores `2·3·1 − 3 = 3`.

Worked example: the window `EEEEEEEGSPQEEEEEEEEE` (W = 20) with pattern `EE` contains two E-runs with 6 + 8 = 14 overlapping matches (H = 14). Dropping a flank residue would cost a match (−4) and save only one residue (+1), so the whole window is its own best sub-window: score = 2·2·14 − 20 = **+36**.

Merging matters: in `QQQQEEEEEEEQ` (pattern `E`), the matched windows `1-10` and `2-11` overlap and form the region `1-11`. Its best sub-window is `[5-11] EEEEEEE`, scoring 2·7 − 7 = **+7**; window by window, the best would be +6. Because windows that overlap or touch are joined before scoring, an enriched stretch longer than a single window is scored as a whole.

### Subcommand: nmdfs (HGVS frameshift annotation)

```bash
python sertool.py nmdfs HGVS [HGVS ...] [--input FILE] [--output DIR] [--species human|mouse] [--download] [--gtf FILE --fasta FILE] [--data-dir DIR] [--verbose] [--force-reparse] [--cache-dir DIR]
```

An offline pipeline: parses the transcript structure from a GTF file and the genome from an indexed FASTA (pyfaidx), splices the exons in silico and applies the HGVS variant to the CDS + 3′UTR sequence, re-translates, and classifies the NMD effect locally. No network access is needed at run time.

**Species**: `--species human` (default) or `--species mouse`. Mouse uses RefSeq GRCm39 (`GCF_000001635.27`) for `NM_*/NR_*` transcripts and GENCODE vM36 GRCm39 for everything else; the reference files download on first use and are cached exactly like the human ones. Transcript IDs are species-specific (mouse `Actb` is `NM_007393.5`), so pass mouse transcripts with `--species mouse` and human transcripts with the default.

**Input**: one or more HGVS strings and/or a file of HGVS entries (one per line, `#` for comments) via `--input FILE`:

```bash
python sertool.py nmdfs "NM_007294.4:c.5266dup"
python sertool.py nmdfs "NM_007294.4:c.5266dup" "NM_000546.5:c.743G>A"
python sertool.py nmdfs --input example/hgvs_list.txt
```

For VCF-based workflows, the package includes `scripts/NMDFrameshift.pm`, a VEP plugin that annotates frameshift variants from VCF input; its `NMDEscape` values map to the Python `nmder` values as `NMDER1`/`NMDER2`/`NMDER3` → same, `NMD` → `NMD_target`, `NoPTC` → `Express`. Note that the plugin strips the terminal `*` from its protein fields, while the Python JSON keeps it.

**Output**: `--output DIR` (default `./Result/nmdfs`) creates one subfolder per query, holding `<query>.json` (characters not allowed in file names, such as `:` and `>`, become `_`):

```
./Result/nmdfs/
  NM_007294.4_c.5266dup/NM_007294.4_c.5266dup.json
```

For a single query, `--output out.json` writes a file directly.

**Reference data (auto-managed inside the package)**

- Stored in the package's own `data/` directory; the tool never reads from folders outside its installation.
- On first use it checks for the needed reference files: `NM_*`/`NR_*` transcripts → **RefSeq GRCh38.p14** (GCF_000001405.40, NCBI); everything else → **GENCODE v49 GRCh38 primary assembly** (EBI). If missing, it asks whether to download them (~1 GB from the official sources); downloaded once, reused for all future runs.
- `--download` skips the question; `--data-dir` stores them elsewhere; `--gtf FILE --fasta FILE` (both together) point at existing files.
- The first conversion of a new GTF builds a parse cache next to the reference FASTA (`<fasta_dir>/.cache`, overridable with `--cache-dir`); later conversions load instantly.

**JSON fields**: `input_hgvs`, `gene_name`, `hgvsc`, `hgvsp` (protein change in HGVS p. notation), `vcf_info` (chromosome/position/ref/alt derived from the reference), `reference_cds`, `reference_protein`, `alternative_cds`, `alternative_protein`, `nmder`. `reference_protein` and `alternative_protein` include the terminal stop as `*`. `vcf_info` is left empty (with a warning printed) when the variant cannot be expressed as a single VCF record (delins variants and variants crossing a splice junction). All descriptions are tool-derived predictions and are therefore reported without the HGVS parentheses (i.e. `p.Phe508del`, not `p.(Phe508del)`). Variants that change the translation initiation codon are reported as `p.Met1?` (HGVS start-lost, protein product unknown) with `nmder` `Express`; N-terminal changes that leave the start codon intact are described from the alternative protein sequence.

**`nmder` values**: `NMDER1` (PTC within the first 50 aa), `NMDER2` (PTC > 400 nt from the next splice site), `NMDER3` (PTC in the last exon or the last 50 nt of the penultimate exon), `NMD_target` (NMD-sensitive), `Express` (no PTC, including in-frame variants and substitutions that do not create a premature stop). Any variant class creating a PTC is classified, not only frameshifts. A PTC inside an inserted or duplicated stretch is attributed to the variant breakpoint (duplicated bases are mapped back by their offset); this is an approximation that only matters near exon boundaries.

Runnable examples: `python example/run_nmd_examples.py [--download]` (sample list in `example/hgvs_list.txt`).

## Repository structure

```
sertool.py                unified entry point (subcommands: scan [default], nmdfs)
scripts/scan.py           SER detection CLI
scripts/nmdframeshift.py  HGVS annotation pipeline (offline GTF/FASTA mode)
scripts/NMDFrameshift.pm  VEP plugin for the same annotation (VCF input via VEP)
scripts/ser_common.py     shared library (threshold model, scanning driver, Excel export)
scripts/ser_tool.*.so     optional compiled scan kernel for CPython 3.8 (Linux x86-64)
scripts/rust/             source of the compiled kernel
example/                  runnable examples (run_scan_examples.py, run_nmd_examples.py),
                          HGVS sample list (hgvs_list.txt) and example inputs
                          (test_protein.fasta, test_dna.fasta)
```

## Dataset

We generated a dataset of HGVS frameshift sequences and developed a web-based tool for analysis, both of which are available at https://www.sertool.net. The dataset was processed, filtered, and standardized to construct a comprehensive collection of variant sequences for downstream analysis of repetitive motifs and functional impact assessment. VCF files were obtained by August 2, 2025.

## About

- Website: https://www.sertool.net
- bio.tools: https://bio.tools/sertool
- Contact: rennmeng@smail.nju.edu.cn

## License

Released under the [MIT License](LICENSE).
