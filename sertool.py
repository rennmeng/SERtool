#!/usr/bin/env python3
"""SERtool - unified command-line entry point.

Detection of Sequence-Enriched Regions (SER) in proteins and nucleic acids,
plus the HGVS frameshift annotation pipeline.

Subcommands:
  scan   SER detection: scan sequences for residue patterns with dynamic
         hit thresholds (the classic SERtool behaviour; this is also the
         default when no subcommand is given)
  nmdfs  HGVS annotation pipeline: GTF/genome FASTA -> sequence extraction
         -> NMD classification -> JSON (standalone; reference data lives in
         the package's data/ dir and is offered for download when missing)

Examples:
  python sertool.py scan D-E --input test_protein.fasta --point 18 20 30 50
  python sertool.py D-E --input test_protein.fasta            # scan is the default
  python sertool.py nmdfs "NM_007294.4:c.5266dup" --output Result
  python sertool.py nmdfs --input hgvs_list.txt --output Result
"""

import sys

from scripts.nmdframeshift import main as nmd_main
from scripts.scan import main as scan_main

SUBCOMMANDS = ('scan', 'nmdfs', 'nmdframeshift')


def usage():
    return __doc__


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)

    if not argv or argv[0] in ('-h', '--help', 'help'):
        print(usage())
        return 0

    cmd, rest = argv[0], argv[1:]
    if cmd == 'scan':
        return scan_main(rest) or 0
    if cmd in ('nmdfs', 'nmdframeshift'):
        return nmd_main(rest) or 0
    if cmd in ('-V', '--version'):
        print('SERtool 2.3.2')
        return 0

    # no (or unknown) subcommand: keep the classic behaviour and treat the
    # whole argument list as a scan invocation
    return scan_main(argv) or 0


if __name__ == "__main__":
    sys.exit(main())
