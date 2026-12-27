#!/usr/bin/env python3
"""SER nmdframeshift pipeline examples (offline HGVS annotation).

Usage:
    python example/run_nmd_examples.py [--download]

Demonstrates both input styles of the `nmdfs` subcommand:
  1. a single HGVS string:   nmdfs NM_007294.4:c.5266dup --output OUT
  2. a list file:            nmdfs --input hgvs_list.txt --output OUT
Each query gets its own output subfolder named after the query
(OUT/<query>/<query>.json).

Reference data (GENCODE/RefSeq GRCh38) is auto-managed inside the
package's data/ directory: on first use the tool detects whether the
needed files are present and asks whether to download them (~1 GB from
GENCODE/NCBI official sources). Pass --download to skip the question
(useful for non-interactive runs).

Requires the python package pyfaidx. The first conversion of a new GTF
builds a parse cache; later runs load instantly.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PY = sys.executable
ENTRY = os.path.join(ROOT, 'sertool.py')
OUT = os.path.join(HERE, 'out', 'nmd')
HGVS_FILE = os.path.join(HERE, 'hgvs_list.txt')


def call(args):
    print('  $', ' '.join(args))
    return subprocess.call(args)


def main():
    argv = sys.argv[1:]
    download = '--download' in argv
    os.makedirs(OUT, exist_ok=True)
    failed = []

    print('=' * 50)
    print('[nmd examples] offline annotation mode')
    if download:
        print('[download] reference data will be downloaded automatically if missing')

    # 1) single HGVS input
    print('-' * 50)
    print('[example] single HGVS')
    args = [PY, ENTRY, 'nmdfs', 'NM_007294.4:c.5266dup', '--output', OUT]
    if download:
        args.append('--download')
    if call(args) != 0:
        failed.append('single')

    # 2) list input (one HGVS per line in hgvs_list.txt)
    print('-' * 50)
    print('[example] list input: hgvs_list.txt')
    args = [PY, ENTRY, 'nmdfs', '--input', HGVS_FILE, '--output', OUT]
    if download:
        args.append('--download')
    if call(args) != 0:
        failed.append('list')

    print('=' * 50)
    print(f'finished. Reports under: {OUT}/<query>/<query>.json')
    if failed:
        print(f'failed items: {failed}')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
