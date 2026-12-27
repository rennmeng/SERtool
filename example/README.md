# Examples

Runnable example scripts, sample sequences and an HGVS sample list.

| File | Contents | Environment |
|---|---|---|
| `run_scan_examples.py` | All 8 scan examples from the README (`sertool.py scan`) | local / Linux |
| `run_nmd_examples.py`  | HGVS annotation examples (`sertool.py nmdfs`, offline GTF/FASTA mode) | local / Linux |
| `hgvs_list.txt`        | Sample HGVS variant list (one per line, `#` = comment) | used by `run_nmd_examples.py` |
| `test_protein.fasta`   | Sample protein sequences (input for the README examples) | - |
| `test_dna.fasta`       | Sample nucleic-acid sequence (input for example 6) | - |
| `out/`                 | Output directory for example runs (auto-created, gitignored) | - |

## Scan examples

```bash
cd example
python run_scan_examples.py
```

The script locates `sertool.py` at the repository root and the sample
sequences in this directory; reports are written to `example/out/scan/`.

## nmdfs examples

```bash
cd example
python run_nmd_examples.py            # asks whether to download reference data
python run_nmd_examples.py --download # skip the question, download directly
```

The script shows both input styles of `nmdfs`: a single HGVS string and a
list file (`--input hgvs_list.txt`). Each query gets its own output folder
named after the query: `example/out/nmd/<query>/<query>.json` (characters
not allowed in file names, such as `:` and `>`, become `_`).

Reference data (GENCODE / RefSeq GRCh38) is managed by the tool itself and
stored in the **package's own `data/` directory** - it never reads from
folders outside the installation. The first run downloads ~1 GB from the
official sources (GENCODE / NCBI) and reuses it forever. Notes:

- `NM_*`/`NR_*` transcripts automatically use the RefSeq reference,
  everything else GENCODE;
- or point at existing reference files with `--gtf FILE --fasta FILE`
  (both required);
- the first conversion of a new GTF builds a parse cache next to the
  reference FASTA (`<fasta_dir>/.cache`); later runs load instantly.

## About the HGVS samples

The BRCA1/BRCA2/CFTR/TP53 variants in `hgvs_list.txt` are well-known
literature mutations that resolve cleanly; the trailing CDK11B entry is a
placeholder - replace it with the variants you actually care about.
