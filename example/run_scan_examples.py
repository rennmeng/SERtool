#!/usr/bin/env python3
"""SER scan examples (README examples 1-8), runnable end to end.

Usage:
    python example/run_scan_examples.py

Outputs are written to example/out/scan/<name>/. Each example invokes
`sertool.py scan` in a subprocess, exactly like the README commands.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PY = sys.executable
ENTRY = os.path.join(ROOT, 'sertool.py')
FASTA_P = os.path.join(HERE, 'test_protein.fasta')
FASTA_D = os.path.join(HERE, 'test_dna.fasta')
OUT = os.path.join(HERE, 'out', 'scan')

EXAMPLES = [
    ('ex01_all20aa', ['A,C,D,E,F,G,H,I,K,L,M,N,P,Q,R,S,T,V,W,Y',
                      '--input', FASTA_P,
                      '--point', '18', '20', '30', '50']),
    ('ex02_motif_DE', ['DE', '--input', FASTA_P,
                       '--point', '5', '20', '10', '50']),
    ('ex03_same_class', ['D-E', '--input', FASTA_P,
                         '--point', '18', '20', '30', '50']),
    ('ex04_wildcard', ['S.R', '--input', FASTA_P,
                       '--point', '3', '20', '6', '50']),
    ('ex05_fix_mode', ['E', '--input', FASTA_P, '--mode', 'fix',
                       '--point', '30', '50']),
    ('ex06_nucleic_acids', ['AT', '--input', FASTA_D, '--mode', 'fix',
                            '--point', '8', '16']),
    ('ex07_score_mode', ['E', '--input', FASTA_P, '--start', '15',
                         '--mode', 'score', '10']),
    ('ex08_proportion_mode', ['E', '--input', FASTA_P, '--start', '10',
                              '--mode', 'proportion', '1']),
]


def main():
    os.makedirs(OUT, exist_ok=True)
    failed = []
    for name, args in EXAMPLES:
        out_dir = os.path.join(OUT, name)
        print('=' * 50)
        print(f'[example] {name}')
        print(f'  $ {PY} {ENTRY} scan {" ".join(args)} --output {out_dir}')
        code = subprocess.call([PY, ENTRY, 'scan'] + args + ['--output', out_dir])
        if code == 0:
            print(f'[done] {name} -> {out_dir}')
        else:
            print(f'[FAILED] {name}')
            failed.append(name)
    print('=' * 50)
    print(f'finished: {len(EXAMPLES) - len(failed)}/{len(EXAMPLES)} examples succeeded'
          + (f'; failed: {failed}' if failed else ''))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
