#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
nmdframeshift - offline HGVS annotation pipeline (fully self-contained)

Entry point: python sertool.py nmdfs HGVS [options]
or directly: python scripts/nmdframeshift.py HGVS [options]

Flow: HGVS -> parse GTF + genome FASTA (pyfaidx) -> splice exons -> apply
variant -> translate -> NMD classification -> JSON output.

Reference data (auto-managed, stored in the package's own data/ directory):
  - At run time the tool first checks whether the needed reference files
    exist in data/;
  - if --gtf/--fasta are not given and the files are missing, it asks
    whether to download them from the official sources:
      NM_*/NR_* transcripts -> RefSeq (GCF_000001405.40_GRCh38.p14, NCBI)
      everything else       -> GENCODE v49 GRCh38 primary assembly (EBI)
  - downloaded once and reused forever; or provide existing files via
    --gtf/--fasta;
  - the first conversion of a new GTF builds a pickle cache stored next
    to the reference FASTA (<fasta_dir>/.cache); later conversions load
    instantly.

Output JSON fields:
  input_hgvs, gene_name, hgvsc, hgvsp, vcf_info,
  wildtype_cds, wildtype_protein, mutant_cds, mutant_protein, nmder
nmder values: NMDER1 / NMDER2 / NMDER3 / NMD_target / Express
"""

import argparse
import gzip
import hashlib
import json
import os
import pickle
import re
import sys
import time
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

from tqdm import tqdm

try:
    from scripts.ser_common import cprint, setup_logger
except ImportError:  # direct execution: python scripts/nmdframeshift.py
    from ser_common import cprint, setup_logger

# pyfaidx is imported lazily inside FastaReader: --help and reference-data
# management work without it; the conversion itself needs it.

# ===========================================================================
# Reference data registry and auto-management (package-internal data/ dir:
# detect -> ask -> download from official sources)
# ===========================================================================

DATA_DIR_NAME = 'data'

GENCODE_SET = {
    'label': 'GENCODE v49 GRCh38 primary assembly',
    'gtf_name': 'gencode.v49.primary_assembly.annotation.gtf.gz',
    'fasta_name': 'GRCh38.primary_assembly.genome.fa',
    'gtf_url': 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz',
    'fasta_url': 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.primary_assembly.genome.fa.gz',
    'approx_mb': 1000,   # gtf.gz ~50MB + genome ~3.3GB unpacked (~1GB download)
}
REFSEQ_SET = {
    'label': 'RefSeq GRCh38.p14 (GCF_000001405.40)',
    'gtf_name': 'GCF_000001405.40_GRCh38.p14_genomic.gtf.gz',
    'fasta_name': 'GCF_000001405.40_GRCh38.p14_genomic.fna',
    'gtf_url': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz',
    'fasta_url': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz',
    'approx_mb': 1000,   # gtf.gz ~40MB + genome ~3.3GB unpacked (~1GB download)
}


def _default_data_dir() -> str:
    """The package-internal data/ directory (next to sertool.py)."""
    return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        DATA_DIR_NAME)


def _download(url: str, dest_path: str) -> None:
    """Streamed download with a tqdm progress bar (stdlib + tqdm only)."""
    import urllib.request

    print(f"  Downloading: {url}")
    req = urllib.request.urlopen(url, timeout=120)
    total = int(req.headers.get('Content-Length') or 0)
    done = 0
    with open(dest_path, 'wb') as f, tqdm(total=total or None, unit='B',
                                          unit_scale=True, unit_divisor=1024,
                                          desc='  Downloading', ncols=90,
                                          leave=True) as bar:
        while True:
            chunk = req.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
            done += len(chunk)
            bar.update(len(chunk))
    req.close()


def _gunzip(src_path: str, dest_path: str) -> None:
    """Streamed gzip decompression with a tqdm progress bar."""
    print(f"  Extracting: {src_path} -> {dest_path}")
    total = os.path.getsize(src_path)
    with gzip.open(src_path, 'rb') as src, open(dest_path, 'wb') as dst, \
            tqdm(total=total, unit='B', unit_scale=True, unit_divisor=1024,
                 desc='  Extracting', ncols=90, leave=True) as bar:
        while True:
            chunk = src.read(1 << 20)
            if not chunk:
                break
            dst.write(chunk)
            bar.update(len(chunk))


def _ref_key(hgvs: str) -> str:
    """Reference set for a transcript: NM_*/NR_* -> RefSeq, else GENCODE."""
    return 'refseq' if hgvs.startswith(('NM_', 'NR_')) else 'gencode'


def _ensure_one(spec: Dict, data_dir: str, download: bool) -> Tuple[str, str]:
    """Check one reference set in data/, ask/download if missing."""
    label = 'RefSeq' if spec is REFSEQ_SET else 'GENCODE'
    os.makedirs(data_dir, exist_ok=True)
    gtf_path = os.path.join(data_dir, spec['gtf_name'])
    fasta_path = os.path.join(data_dir, spec['fasta_name'])

    if os.path.exists(gtf_path) and os.path.exists(fasta_path):
        print(f"  ✓ {label} reference files ready ({data_dir})")
        return gtf_path, fasta_path

    print(f"  ✗ {label} GRCh38 reference files not found:")
    print(f"    {gtf_path}")
    print(f"    {fasta_path}")

    if not download:
        if not sys.stdin.isatty():
            sys.exit("Error: cannot confirm the download in a non-interactive "
                     "environment. Re-run with --download, or provide existing "
                     "files via --gtf/--fasta.")
        ans = input(f"  Download the {label} GRCh38 reference files now "
                    f"(~{spec['approx_mb']} MB, downloaded once and reused)? "
                    "[Y/n]: ")
        if ans.strip().lower() in ('n', 'no'):
            sys.exit("Error: reference files were not fetched. Re-run with "
                     "--download to download them, or provide existing files "
                     "via --gtf/--fasta.")

    print(f"  Downloading {label} reference files (one-time step)...")
    _download(spec['gtf_url'], gtf_path)
    _download(spec['fasta_url'], fasta_path + '.gz')
    _gunzip(fasta_path + '.gz', fasta_path)
    os.remove(fasta_path + '.gz')
    print(f"  ✓ Reference files ready: {data_dir}")
    return gtf_path, fasta_path


def ensure_references(queries: List[str], data_dir: str, download: bool = False,
                      gtf_override: Optional[str] = None,
                      fasta_override: Optional[str] = None) -> Dict[str, Tuple[str, str]]:
    """Make sure reference files are ready for all queries.

    Returns {key: (gtf, fasta)} where key is 'custom' when --gtf/--fasta
    were given, otherwise 'refseq' / 'gencode' for the sets actually needed
    by the query list (NM_*/NR_* -> RefSeq, everything else -> GENCODE).
    """
    if gtf_override or fasta_override:
        if not (gtf_override and fasta_override):
            sys.exit("Error: --gtf and --fasta must be provided together")
        return {'custom': (gtf_override, fasta_override)}

    refs: Dict[str, Tuple[str, str]] = {}
    for key in sorted({_ref_key(q) for q in queries}):
        spec = REFSEQ_SET if key == 'refseq' else GENCODE_SET
        refs[key] = _ensure_one(spec, data_dir, download)
    return refs


# ===========================================================================
# GTF / FASTA parsing and local conversion
# ===========================================================================


class GTFExonParser:
    def __init__(self, gtf_file: str, cache_dir: str = ".cache", force_reparse: bool = False):
        self.gtf_file = gtf_file
        self.cache_dir = cache_dir
        self.transcript_exons: Dict[str, List[Dict]] = defaultdict(list)
        self.transcript_info: Dict[str, Dict] = {}
        self.gtf_format = "unknown"

        os.makedirs(cache_dir, exist_ok=True)

        if not force_reparse and self._load_from_cache():
            print(f"  ✓ Loaded from cache: {len(self.transcript_exons)} transcripts")
        else:
            if force_reparse:
                print("  Force re-parsing GTF file...")
            else:
                print("  Cache not found or stale, parsing GTF file...")
            self._parse_gtf()
            self._save_to_cache()
            print(f"  ✓ Parsed {len(self.transcript_exons)} transcripts")
            print(f"  GTF format: {self.gtf_format}")

    def _get_cache_key(self) -> str:
        mtime = os.path.getmtime(self.gtf_file)
        size = os.path.getsize(self.gtf_file)
        key = f"{self.gtf_file}_{mtime}_{size}"
        return hashlib.md5(key.encode()).hexdigest()

    def _get_cache_path(self) -> str:
        cache_key = self._get_cache_key()
        return os.path.join(self.cache_dir, f"gtf_cache_{cache_key}.pkl")

    def _load_from_cache(self) -> bool:
        cache_path = self._get_cache_path()
        if not os.path.exists(cache_path):
            return False

        try:
            with open(cache_path, 'rb') as f:
                data = pickle.load(f)
                self.transcript_exons = defaultdict(list)
                self.transcript_exons.update(data['exons'])
                self.transcript_info = data['info']
                self.gtf_format = data.get('gtf_format', 'unknown')
            return True
        except Exception as e:
            print(f"  Cache load failed: {e}")
            return False

    def _save_to_cache(self):
        cache_path = self._get_cache_path()
        try:
            data = {
                'exons': dict(self.transcript_exons),
                'info': self.transcript_info,
                'gtf_format': self.gtf_format
            }
            with open(cache_path, 'wb') as f:
                pickle.dump(data, f, protocol=pickle.HIGHEST_PROTOCOL)
        except Exception as e:
            print(f"  Cache save failed: {e}")

    def _detect_gtf_format(self, attrs: str) -> str:
        if 'gene_id "' in attrs and 'transcript_id "' in attrs:
            if 'ENSG' in attrs or 'ENST' in attrs:
                return "gencode"
            elif 'GeneID:' in attrs:
                return "refseq"
        return "unknown"

    def _parse_attributes(self, attrs: str) -> Dict[str, str]:
        result = {}
        pattern = r'(\S+)\s+"([^"]+)"'
        for match in re.finditer(pattern, attrs):
            result[match.group(1)] = match.group(2)
        return result

    def _parse_gtf(self):
        opener = gzip.open if self.gtf_file.endswith('.gz') else open
        with opener(self.gtf_file, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    continue

                fields = line.strip().split('\t')
                if len(fields) < 9:
                    continue

                chrom, source, feature, start, end, score, strand, frame, attrs = fields
                start, end = int(start), int(end)

                attr_dict = self._parse_attributes(attrs)

                if self.gtf_format == "unknown":
                    self.gtf_format = self._detect_gtf_format(attrs)

                transcript_id = attr_dict.get('transcript_id', '')
                if not transcript_id or transcript_id == '':
                    continue

                gene_name = attr_dict.get('gene_name', attr_dict.get('gene', ''))
                gene_id = attr_dict.get('gene_id', '')

                if transcript_id not in self.transcript_info:
                    self.transcript_info[transcript_id] = {
                        'gene_id': gene_id,
                        'gene_name': gene_name,
                        'gene_type': attr_dict.get('gene_biotype', attr_dict.get('gene_type', '')),
                        'transcript_type': attr_dict.get('transcript_biotype', attr_dict.get('transcript_type', '')),
                        'chrom': chrom,
                        'strand': strand,
                        'start_codon': None,
                        'stop_codon': None,
                    }

                if feature == 'exon':
                    exon_number = int(attr_dict.get('exon_number', 0))
                    self.transcript_exons[transcript_id].append({
                        'chrom': chrom,
                        'start': start,
                        'end': end,
                        'strand': strand,
                        'exon_number': exon_number
                    })
                elif feature == 'CDS':
                    if 'cds' not in self.transcript_info[transcript_id]:
                        self.transcript_info[transcript_id]['cds'] = []
                    self.transcript_info[transcript_id]['cds'].append({
                        'start': start,
                        'end': end,
                        'frame': frame
                    })
                elif feature == 'UTR':
                    if 'utr' not in self.transcript_info[transcript_id]:
                        self.transcript_info[transcript_id]['utr'] = []
                    self.transcript_info[transcript_id]['utr'].append({
                        'start': start,
                        'end': end,
                        'type': attr_dict.get('utr_type', '')
                    })
                elif feature == 'start_codon':
                    self.transcript_info[transcript_id]['start_codon'] = {
                        'start': start,
                        'end': end,
                        'frame': frame
                    }
                elif feature == 'stop_codon':
                    self.transcript_info[transcript_id]['stop_codon'] = {
                        'start': start,
                        'end': end,
                        'frame': frame
                    }

        for tid in self.transcript_exons:
            self.transcript_exons[tid].sort(key=lambda x: x['exon_number'])

        for tid in self.transcript_info:
            if 'cds' in self.transcript_info[tid]:
                self.transcript_info[tid]['cds'].sort(key=lambda x: x['start'])
            if 'utr' in self.transcript_info[tid]:
                self.transcript_info[tid]['utr'].sort(key=lambda x: x['start'])

    def find_by_base(self, base_id: str) -> Optional[str]:
        """Find a stored transcript whose version-stripped id equals base_id.

        GTF transcript ids usually carry a version (e.g. NM_000546.6); a
        query may use a different version (NM_000546.5) or none. This
        maps the base id (NM_000546) to the stored versioned id.
        """
        if getattr(self, '_base_index', None) is None:
            index = {}
            for tid in self.transcript_exons:
                base = re.sub(r'\.\d+$', '', tid)
                index.setdefault(base, tid)
            self._base_index = index
        return self._base_index.get(base_id)

    def get_exons(self, transcript_id: str) -> Optional[List[Dict]]:
        return self.transcript_exons.get(transcript_id)

    def get_transcript_info(self, transcript_id: str) -> Optional[Dict]:
        return self.transcript_info.get(transcript_id)

    def get_transcript_count(self) -> int:
        return len(self.transcript_exons)


class FastaReader:
    def __init__(self, fasta_file: str):
        try:
            from pyfaidx import Fasta
        except ImportError:
            sys.exit("Error: local annotation needs the 'pyfaidx' package "
                     "(pip install pyfaidx)")
        self.fasta_file = fasta_file
        print(f"  Loading FASTA index: {fasta_file}")
        self.fasta = Fasta(fasta_file, sequence_always_upper=True)
        print(f"  ✓ Loaded {len(self.fasta.keys())} chromosomes")

    def fetch_sequence(self, chrom: str, start_1based: int, end_1based: int) -> str:
        try:
            seq = self.fasta[chrom][start_1based - 1:end_1based]
            return str(seq).upper()
        except KeyError:
            alt_names = []
            if chrom.startswith('chr'):
                alt_names.append(chrom[3:])
                alt_names.append(f"NC_{chrom[3:]}")
            elif chrom.startswith('NC_'):
                alt_names.append(chrom)
                alt_names.append(f"chr{chrom}")
            else:
                alt_names.append(f"chr{chrom}")
                alt_names.append(f"NC_{chrom}")

            for alt_chrom in alt_names:
                try:
                    seq = self.fasta[alt_chrom][start_1based - 1:end_1based]
                    return str(seq).upper()
                except KeyError:
                    continue

            raise ValueError(f"chromosome {chrom} not found in FASTA")

    def fetch_base(self, chrom: str, pos_1based: int) -> str:
        return self.fetch_sequence(chrom, pos_1based, pos_1based)

    @staticmethod
    def get_reverse_complement(seq: str) -> str:
        complement = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
        return ''.join(complement.get(base, 'N') for base in seq[::-1])


class ProteinTranslator:
    CODON_TABLE = {
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
    }

    @classmethod
    def translate(cls, cds_seq: str) -> Tuple[str, str]:
        """Translate a CDS sequence into a protein sequence."""
        protein = []
        stop_codon_position = None

        # make sure the length is a multiple of 3
        seq_len = len(cds_seq)
        if seq_len % 3 != 0:
            cds_seq = cds_seq[:seq_len - (seq_len % 3)]

        for i in range(0, len(cds_seq) - 2, 3):
            codon = cds_seq[i:i + 3]
            if len(codon) == 3:
                aa = cls.CODON_TABLE.get(codon, 'X')
                if aa == '*':
                    stop_codon_position = i + 3
                    protein.append('*')
                    break
                protein.append(aa)

        # if no stop codon was hit, check the tail of the sequence
        if stop_codon_position is None and len(cds_seq) > 0:
            last_codon = cds_seq[-3:] if len(cds_seq) >= 3 else ''
            if last_codon in ['TAA', 'TAG', 'TGA']:
                aa = cls.CODON_TABLE.get(last_codon, 'X')
                if aa == '*':
                    protein.append('*')
                    stop_codon_position = len(cds_seq)

        if stop_codon_position:
            cds_until_stop = cds_seq[:stop_codon_position]
        else:
            cds_until_stop = cds_seq

        return ''.join(protein), cds_until_stop

    @classmethod
    def get_amino_acid_three_letter(cls, aa: str) -> str:
        mapping = {
            'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
            'E': 'Glu', 'Q': 'Gln', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
            'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
            'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
            '*': 'Ter'
        }
        return mapping.get(aa, aa)


class HGVSConverter:
    def __init__(self, gtf_parser: GTFExonParser, fasta_reader: FastaReader):
        self.gtf_parser = gtf_parser
        self.fasta_reader = fasta_reader
        self.translator = ProteinTranslator()

    def parse_hgvs(self, hgvs: str) -> Tuple[str, str, int, Optional[int], Optional[str]]:
        patterns = [
            r'^([^:]+):c\.(\d+)(?:_(\d+))?(del|dup|ins|>)(.*)$',
            r'^([^:]+):c\.(\d+)([A-Z])>([A-Z])$',
        ]

        for pattern in patterns:
            match = re.match(pattern, hgvs)
            if match:
                groups = match.groups()
                if len(groups) == 5:
                    transcript_id = groups[0]
                    pos1 = int(groups[1])
                    pos2 = int(groups[2]) if groups[2] else None
                    var_type = groups[3]
                    var_seq = groups[4] if groups[4] else None
                    return transcript_id, var_type, pos1, pos2, var_seq
                elif len(groups) == 4:
                    transcript_id = groups[0]
                    pos1 = int(groups[1])
                    return transcript_id, '>', pos1, None, groups[3]

        raise ValueError(f"Invalid HGVS format: {hgvs}")

    def _remove_version(self, transcript_id: str) -> str:
        return re.sub(r'\.\d+$', '', transcript_id)

    def _find_transcript(self, transcript_id: str) -> Tuple[Optional[str], bool]:
        exons = self.gtf_parser.get_exons(transcript_id)
        if exons:
            return transcript_id, False

        base_id = self._remove_version(transcript_id)
        if base_id != transcript_id:
            exons = self.gtf_parser.get_exons(base_id)
            if exons:
                return base_id, True
            # the GTF may store a different/ranged version of the same
            # transcript (e.g. query .5, GTF .6); fall back by base id
            cand = self.gtf_parser.find_by_base(base_id)
            if cand and self.gtf_parser.get_exons(cand):
                return cand, True

        return None, False

    def _get_cds_start_in_cdna(self, transcript_id: str) -> int:
        found_id, _ = self._find_transcript(transcript_id)
        if not found_id:
            return 0

        info = self.gtf_parser.get_transcript_info(found_id)
        if not info or 'cds' not in info:
            return 0

        cds_regions = info['cds']
        if not cds_regions:
            return 0

        exons = self.gtf_parser.get_exons(found_id)
        if not exons:
            return 0

        strand = exons[0]['strand']

        if strand == '+':
            cds_start = min(r['start'] for r in cds_regions)
            cds_end = max(r['end'] for r in cds_regions)
        else:
            cds_start = min(r['start'] for r in cds_regions)
            cds_end = max(r['end'] for r in cds_regions)

        cdna_pos = 0
        cdna_cds_start = None

        for exon in exons:
            exon_start = exon['start']
            exon_end = exon['end']

            if strand == '+':
                if exon_end >= cds_start and exon_start <= cds_end:
                    local_start = max(exon_start, cds_start)
                    if cdna_cds_start is None:
                        cdna_cds_start = cdna_pos + (local_start - exon_start) + 1
            else:
                if exon_end >= cds_start and exon_start <= cds_end:
                    local_end = min(exon_end, cds_end)
                    if cdna_cds_start is None:
                        cdna_cds_start = cdna_pos + (exon_end - local_end) + 1

            cdna_pos += exon_end - exon_start + 1

        return cdna_cds_start if cdna_cds_start else 0

    def cdna_to_genomic(self, transcript_id: str, cdna_pos: int) -> Tuple[str, int, str]:
        found_id, _ = self._find_transcript(transcript_id)
        if not found_id:
            raise ValueError(f"Transcript {transcript_id} not found")

        exons = self.gtf_parser.get_exons(found_id)
        if not exons:
            raise ValueError(f"Transcript {found_id} not found")

        strand = exons[0]['strand']
        cumulative = 0

        for exon in exons:
            exon_len = exon['end'] - exon['start'] + 1
            if cumulative + exon_len >= cdna_pos:
                offset = cdna_pos - cumulative

                if strand == '+':
                    genomic_pos = exon['start'] + offset - 1
                else:
                    genomic_pos = exon['end'] - offset + 1

                return exon['chrom'], genomic_pos, strand
            cumulative += exon_len

        raise ValueError(f"cDNA position {cdna_pos} beyond transcript length")

    def get_transcript_sequence(self, transcript_id: str, start: int = 1, end: Optional[int] = None) -> str:
        found_id, _ = self._find_transcript(transcript_id)
        if not found_id:
            raise ValueError(f"Transcript {transcript_id} not found")

        exons = self.gtf_parser.get_exons(found_id)
        if not exons:
            raise ValueError(f"Transcript {found_id} not found")

        total_len = sum(exon['end'] - exon['start'] + 1 for exon in exons)
        if end is None:
            end = total_len

        if start < 1 or end > total_len or start > end:
            raise ValueError(f"Invalid sequence range: {start}-{end} "
                             f"(transcript length: {total_len})")

        strand = exons[0]['strand']
        seq_parts = []
        cumulative = 0

        for exon in exons:
            exon_len = exon['end'] - exon['start'] + 1
            exon_start = max(1, start - cumulative)
            exon_end = min(exon_len, end - cumulative)

            if exon_start <= exon_end:
                if strand == '+':
                    genomic_start = exon['start'] + exon_start - 1
                    genomic_end = exon['start'] + exon_end - 1
                    seq = self.fasta_reader.fetch_sequence(exon['chrom'], genomic_start, genomic_end)
                else:
                    genomic_start = exon['end'] - exon_end + 1
                    genomic_end = exon['end'] - exon_start + 1
                    seq = self.fasta_reader.fetch_sequence(exon['chrom'], genomic_start, genomic_end)
                    seq = self.fasta_reader.get_reverse_complement(seq)

                seq_parts.append(seq)

            cumulative += exon_len
            if cumulative >= end:
                break

        return ''.join(seq_parts)

    def get_cds_sequence(self, transcript_id: str, include_utr: bool = False) -> str:
        """Get the CDS sequence (guaranteed to include the stop codon)."""
        found_id, _ = self._find_transcript(transcript_id)
        if not found_id:
            return ""

        info = self.gtf_parser.get_transcript_info(found_id)
        if not info or 'cds' not in info:
            return ""

        cds_regions = info['cds']
        if not cds_regions:
            return ""

        exons = self.gtf_parser.get_exons(found_id)
        if not exons:
            return ""

        strand = exons[0]['strand']

        if strand == '+':
            cds_start = min(r['start'] for r in cds_regions)
            cds_end = max(r['end'] for r in cds_regions)
        else:
            cds_start = min(r['start'] for r in cds_regions)
            cds_end = max(r['end'] for r in cds_regions)

        stop_codon = info.get('stop_codon')
        stop_codon_start = None
        stop_codon_end = None

        if stop_codon:
            stop_codon_start = stop_codon['start']
            stop_codon_end = stop_codon['end']
        else:
            # without an explicit stop_codon annotation, infer it from the
            # CDS: on the + strand it is the 3 bases after the CDS end; on
            # the - strand, the 3 bases before the CDS start
            if strand == '+':
                last_cds_region = cds_regions[-1]
                stop_codon_start = last_cds_region['end'] + 1
                stop_codon_end = last_cds_region['end'] + 3
            else:
                first_cds_region = cds_regions[0]
                stop_codon_start = first_cds_region['start'] - 3
                stop_codon_end = first_cds_region['start'] - 1

        cdna_pos = 0
        cdna_cds_start = None
        cdna_cds_end = None
        cdna_stop_start = None
        cdna_stop_end = None

        for exon in exons:
            exon_start = exon['start']
            exon_end = exon['end']

            if strand == '+':
                if exon_end >= cds_start and exon_start <= cds_end:
                    local_start = max(exon_start, cds_start)
                    local_end = min(exon_end, cds_end)

                    if cdna_cds_start is None:
                        cdna_cds_start = cdna_pos + (local_start - exon_start) + 1
                    cdna_cds_end = cdna_pos + (local_end - exon_start) + 1

                if stop_codon_start and stop_codon_end:
                    if exon_end >= stop_codon_start and exon_start <= stop_codon_end:
                        local_stop_start = max(exon_start, stop_codon_start)
                        local_stop_end = min(exon_end, stop_codon_end)
                        if cdna_stop_start is None:
                            cdna_stop_start = cdna_pos + (local_stop_start - exon_start) + 1
                        cdna_stop_end = cdna_pos + (local_stop_end - exon_start) + 1

            else:  # strand == '-'
                if exon_end >= cds_start and exon_start <= cds_end:
                    local_start = max(exon_start, cds_start)
                    local_end = min(exon_end, cds_end)

                    if cdna_cds_start is None:
                        cdna_cds_start = cdna_pos + (exon_end - local_end) + 1
                    cdna_cds_end = cdna_pos + (exon_end - local_start) + 1

                if stop_codon_start and stop_codon_end:
                    if exon_end >= stop_codon_start and exon_start <= stop_codon_end:
                        local_stop_start = max(exon_start, stop_codon_start)
                        local_stop_end = min(exon_end, stop_codon_end)
                        if cdna_stop_start is None:
                            cdna_stop_start = cdna_pos + (exon_end - local_stop_end) + 1
                        cdna_stop_end = cdna_pos + (exon_end - local_stop_start) + 1

            cdna_pos += exon_end - exon_start + 1

        if cdna_cds_start is None:
            return ""

        if include_utr:
            total_len = sum(exon['end'] - exon['start'] + 1 for exon in exons)
            return self.get_transcript_sequence(found_id, cdna_cds_start, total_len)
        else:
            if cdna_stop_end:
                return self.get_transcript_sequence(found_id, cdna_cds_start, cdna_stop_end)
            elif cdna_cds_end:
                total_len = sum(exon['end'] - exon['start'] + 1 for exon in exons)
                end_pos = min(cdna_cds_end + 3, total_len)
                return self.get_transcript_sequence(found_id, cdna_cds_start, end_pos)
            else:
                return self.get_transcript_sequence(found_id, cdna_cds_start)

    def apply_variant_to_sequence(self, seq: str, hgvs: str) -> Tuple[str, str, int, int]:
        _, var_type, pos1, pos2, var_seq = self.parse_hgvs(hgvs)

        start_idx = pos1 - 1
        end_idx = (pos2 - 1) if pos2 else start_idx

        if var_type == 'del':
            if pos2:
                mutant = seq[:start_idx] + seq[end_idx + 1:]
            else:
                mutant = seq[:start_idx] + seq[start_idx + 1:]
            return mutant, 'del', start_idx, end_idx

        elif var_type == 'dup':
            dup_seq = seq[start_idx:end_idx + 1]
            mutant = seq[:end_idx + 1] + dup_seq + seq[end_idx + 1:]
            return mutant, 'dup', start_idx, end_idx

        elif var_type == 'ins':
            mutant = seq[:start_idx + 1] + var_seq + seq[start_idx + 1:]
            return mutant, 'ins', start_idx, start_idx

        elif var_type == '>':
            if pos2:
                mutant = seq[:start_idx] + var_seq + seq[end_idx + 1:]
            else:
                mutant = seq[:start_idx] + var_seq + seq[start_idx + 1:]
            return mutant, 'sub', start_idx, end_idx

        else:
            raise ValueError(f"Unsupported variant type: {var_type}")

    def is_frameshift_variant(self, hgvs: str) -> bool:
        """True if the nucleotide change shifts the reading frame.

        A substitution never shifts. An indel shifts when its length is not
        a multiple of 3.
        """
        _, var_type, pos1, pos2, var_seq = self.parse_hgvs(hgvs)
        if var_type == '>':
            return False
        if var_type == 'ins':
            length = len(var_seq)
        elif pos2:
            length = pos2 - pos1 + 1
        else:
            length = 1
        return length % 3 != 0

    def get_protein_change(self, wt_protein: str, mut_protein: str,
                           frameshift: Optional[bool] = None) -> str:
        """HGVS p. notation for the change, exact for in-frame variants.

        frameshift: whether the nucleotide change shifts the reading frame
        (see is_frameshift_variant). When omitted it is inferred from the
        proteins: a frameshift never re-aligns after the changed site, an
        in-frame change does.
        """
        if wt_protein == mut_protein:
            return "p.="

        if not mut_protein:
            return "p.?"

        if not wt_protein.endswith('*'):
            wt_protein = wt_protein + '*'

        if not mut_protein.endswith('*'):
            mut_protein = mut_protein + '*'

        three = self.translator.get_amino_acid_three_letter
        min_len = min(len(wt_protein), len(mut_protein))

        # common prefix and common suffix locate the changed segment exactly,
        # even when the changed codons span two residues
        prefix = 0
        while prefix < min_len and wt_protein[prefix] == mut_protein[prefix]:
            prefix += 1
        suffix = 0
        while (suffix < min_len - prefix
               and wt_protein[len(wt_protein) - 1 - suffix]
               == mut_protein[len(mut_protein) - 1 - suffix]):
            suffix += 1

        wt_seg = wt_protein[prefix:len(wt_protein) - suffix]
        mut_seg = mut_protein[prefix:len(mut_protein) - suffix]
        delta = len(mut_protein) - len(wt_protein)

        if frameshift is None:
            # infer from the proteins: an in-frame change re-aligns after the
            # changed site (identical tails, possibly shifted by the length
            # difference); a frameshift diverges from the site on
            frameshift = not (
                mut_protein[prefix + 1:] == wt_protein[prefix + 1:]
                or (delta < 0 and mut_protein[prefix:] == wt_protein[prefix - delta:])
                or (delta > 0 and mut_protein[prefix + delta:] == wt_protein[prefix:]))

        if frameshift:
            pos = prefix + 1
            wt_aa_3 = three(wt_protein[prefix]) if prefix < len(wt_protein) else '-'
            mut_aa_3 = three(mut_protein[prefix]) if prefix < len(mut_protein) else '-'
            stop_pos = mut_protein.find('*', prefix)
            if stop_pos != -1:
                fs_length = stop_pos - prefix + 1
                if fs_length > 0:
                    return f"p.{wt_aa_3}{pos}{mut_aa_3}fs*{fs_length}"
            return f"p.{wt_aa_3}{pos}{mut_aa_3}fs"

        # --- in-frame change: exact HGVS naming -------------------------
        # stop gained at the changed site: the first changed residue is the
        # new stop (nonsense, p.XaaNNNTer)
        if (prefix < len(mut_protein) and mut_protein[prefix] == '*'
                and wt_seg and wt_protein[prefix] != '*'):
            return f"p.{three(wt_seg[0])}{prefix + 1}Ter"

        if delta == 0:
            # equal lengths: one residue exchanged (missense) or several
            # (delins)
            if len(wt_seg) == 1:
                return f"p.{three(wt_seg)}{prefix + 1}{three(mut_seg)}"
            return (f"p.{three(wt_seg[0])}{prefix + 1}_"
                    f"{three(wt_seg[-1])}{prefix + len(wt_seg)}delins"
                    f"{''.join(three(a) for a in mut_seg)}")

        if delta < 0:
            # deletion of one or more residues, 3'-most position
            start = prefix
            while (start + len(wt_seg) < len(wt_protein)
                   and wt_protein[start] == wt_protein[start + len(wt_seg)]):
                start += 1
            if len(wt_seg) == 1:
                return f"p.{three(wt_seg)}{start + 1}del"
            return (f"p.{three(wt_seg[0])}{start + 1}_"
                    f"{three(wt_seg[-1])}{start + len(wt_seg)}del")

        # insertion between two residues (3'-most position)
        start = prefix
        ins = mut_seg
        while start < len(wt_protein) and wt_protein[start] == ins[0]:
            ins = ins[1:] + ins[0]
            start += 1
        # a duplication of the preceding residues is named dup
        k = len(ins)
        if start - k >= 0 and wt_protein[start - k:start] == ins:
            if k == 1:
                return f"p.{three(ins)}{start}dup"
            return (f"p.{three(ins[0])}{start - k + 1}_"
                    f"{three(ins[-1])}{start}dup")
        left = wt_protein[start - 1] if start > 0 else '-'
        right = wt_protein[start] if start < len(wt_protein) else '-'
        return (f"p.{three(left)}{start}_{three(right)}{start + 1}"
                f"ins{''.join(three(a) for a in ins)}")

    def classify_nmd(self, transcript_id: str, wt_protein: str, mut_protein: str,
                     wt_cds: str, mut_cds: str, hgvs: str) -> str:
        _, var_type, pos1, pos2, var_seq = self.parse_hgvs(hgvs)

        is_frameshift = False

        if var_type in ['del', 'dup', 'ins']:
            if pos2:
                variant_length = pos2 - pos1 + 1
            else:
                variant_length = 1

            if variant_length % 3 != 0:
                is_frameshift = True
        elif var_type == '>':
            if '*' in mut_protein and len(mut_protein) < len(wt_protein):
                is_frameshift = True

        if not is_frameshift:
            return "Express"

        stop_pos = mut_protein.find('*')
        if stop_pos == -1:
            return "Express"

        if stop_pos <= 50:
            return "NMDER1"

        found_id, _ = self._find_transcript(transcript_id)
        if not found_id:
            return "NMD_target"

        exons = self.gtf_parser.get_exons(found_id)
        if not exons:
            return "NMD_target"

        info = self.gtf_parser.get_transcript_info(found_id)
        if not info:
            return "NMD_target"

        cds_regions = info.get('cds', [])
        if not cds_regions:
            return "NMD_target"

        strand = exons[0]['strand']

        cdna_cds_start = self._get_cds_start_in_cdna(found_id)
        if cdna_cds_start == 0:
            return "NMD_target"

        total_len = sum(exon['end'] - exon['start'] + 1 for exon in exons)

        cdna_stop_pos = cdna_cds_start + (stop_pos * 3) - 1

        if cdna_stop_pos > total_len:
            return "NMD_target"

        _, genomic_stop_pos, _ = self.cdna_to_genomic(found_id, cdna_stop_pos)

        exon_idx = -1
        for i, exon in enumerate(exons):
            if exon['start'] <= genomic_stop_pos <= exon['end']:
                exon_idx = i
                break

        if exon_idx == -1:
            return "NMD_target"

        if exon_idx == len(exons) - 1:
            return "NMDER3"

        if exon_idx == len(exons) - 2:
            exon_len = exons[exon_idx]['end'] - exons[exon_idx]['start'] + 1
            if strand == '+':
                dist_to_exon_end = exons[exon_idx]['end'] - genomic_stop_pos
            else:
                dist_to_exon_end = genomic_stop_pos - exons[exon_idx]['start']

            if dist_to_exon_end <= 50:
                return "NMDER3"

        if strand == '+':
            next_exon_start = exons[exon_idx + 1]['start']
            dist_to_next_splice = next_exon_start - genomic_stop_pos
        else:
            next_exon_end = exons[exon_idx + 1]['end']
            dist_to_next_splice = genomic_stop_pos - next_exon_end

        if dist_to_next_splice > 400:
            return "NMDER2"

        return "NMD_target"

    def get_vcf_info(self, hgvs: str, verbose: bool = False) -> Dict:
        transcript_id, var_type, pos1, pos2, var_seq = self.parse_hgvs(hgvs)

        found_id, version_removed = self._find_transcript(transcript_id)
        if not found_id:
            raise ValueError(f"Transcript {transcript_id} not found")

        cdna_cds_start = self._get_cds_start_in_cdna(found_id)
        if cdna_cds_start == 0:
            raise ValueError("Cannot compute the CDS start position in cDNA")

        cdna_pos1 = cdna_cds_start + pos1 - 1
        cdna_pos2 = cdna_cds_start + (pos2 if pos2 else pos1) - 1

        exons = self.gtf_parser.get_exons(found_id)
        if not exons:
            raise ValueError(f"Transcript {found_id} not found")

        chrom = exons[0]['chrom']
        strand = exons[0]['strand']

        chrom_clean = chrom.replace('chr', '')

        if var_type == 'del':
            end_pos = pos2 if pos2 else pos1
            cdna_end_pos = cdna_cds_start + end_pos - 1

            cdna_seq = self.get_transcript_sequence(found_id, cdna_pos1, cdna_end_pos)

            _, genomic_pos_start, _ = self.cdna_to_genomic(found_id, cdna_pos1)
            _, genomic_pos_end, _ = self.cdna_to_genomic(found_id, cdna_end_pos)

            ref_start = min(genomic_pos_start, genomic_pos_end)
            ref_end = max(genomic_pos_start, genomic_pos_end)

            ref_seq = self.fasta_reader.fetch_sequence(chrom, ref_start, ref_end)

            if strand == '-':
                cdna_from_ref = self.fasta_reader.get_reverse_complement(ref_seq)
                if verbose and cdna_seq != cdna_from_ref:
                    print("    ⚠ Warning: cDNA sequence does not match the "
                          "reference-derived sequence")

            if ref_start > 1:
                prev_base = self.fasta_reader.fetch_base(chrom, ref_start - 1)
                ref_allele = prev_base + ref_seq
                alt_allele = prev_base
                vcf_pos = ref_start - 1
            else:
                ref_allele = ref_seq
                alt_allele = '-'
                vcf_pos = ref_start

        elif var_type == 'dup':
            end_pos = pos2 if pos2 else pos1
            cdna_end_pos = cdna_cds_start + end_pos - 1

            _, genomic_pos_start, _ = self.cdna_to_genomic(found_id, cdna_pos1)
            _, genomic_pos_end, _ = self.cdna_to_genomic(found_id, cdna_end_pos)

            ref_start = min(genomic_pos_start, genomic_pos_end)
            ref_end = max(genomic_pos_start, genomic_pos_end)

            ref_seq = self.fasta_reader.fetch_sequence(chrom, ref_start, ref_end)

            ref_allele = ref_seq
            alt_allele = ref_seq + ref_seq
            vcf_pos = ref_start

        elif var_type == 'ins':
            if not var_seq:
                raise ValueError("Insertion requires a sequence")

            _, genomic_pos, _ = self.cdna_to_genomic(found_id, cdna_pos1)

            current_base = self.fasta_reader.fetch_base(chrom, genomic_pos)

            if strand == '-':
                var_seq_forward = self.fasta_reader.get_reverse_complement(var_seq)
            else:
                var_seq_forward = var_seq

            ref_allele = current_base
            alt_allele = current_base + var_seq_forward
            vcf_pos = genomic_pos

        elif var_type == '>':
            end_pos = pos2 if pos2 else pos1
            cdna_end_pos = cdna_cds_start + end_pos - 1

            _, genomic_pos_start, _ = self.cdna_to_genomic(found_id, cdna_pos1)
            _, genomic_pos_end, _ = self.cdna_to_genomic(found_id, cdna_end_pos)

            ref_start = min(genomic_pos_start, genomic_pos_end)
            ref_end = max(genomic_pos_start, genomic_pos_end)

            ref_seq = self.fasta_reader.fetch_sequence(chrom, ref_start, ref_end)

            if strand == '-':
                var_seq_forward = self.fasta_reader.get_reverse_complement(var_seq) if var_seq else ""
            else:
                var_seq_forward = var_seq if var_seq else ""

            ref_allele = ref_seq
            alt_allele = var_seq_forward
            vcf_pos = ref_start

        else:
            raise ValueError(f"Unsupported variant type: {var_type}")

        return {
            'chromosome': chrom_clean,
            'position': str(vcf_pos),
            'ref': ref_allele,
            'alt': alt_allele,
        }

    @staticmethod
    def _empty_result(hgvs: str) -> Dict:
        return {
            "input_hgvs": hgvs,
            "gene_name": "-",
            "hgvsc": "-",
            "hgvsp": "-",
            "vcf_info": {
                "chromosome": "",
                "position": "",
                "ref": "",
                "alt": ""
            },
            "wildtype_cds": "",
            "wildtype_protein": "",
            "mutant_cds": "",
            "mutant_protein": "",
            "nmder": ""
        }

    def convert(self, hgvs: str, verbose: bool = False) -> Dict:
        try:
            transcript_id, var_type, pos1, pos2, var_seq = self.parse_hgvs(hgvs)

            found_id, version_removed = self._find_transcript(transcript_id)
            if not found_id:
                return self._empty_result(hgvs)

            if version_removed and verbose:
                print(f"  ⚠ Transcript version removed: {transcript_id} -> {found_id}")

            exons = self.gtf_parser.get_exons(found_id)
            if not exons:
                return self._empty_result(hgvs)

            strand = exons[0]['strand']
            chrom = exons[0]['chrom']

            if verbose:
                print(f"  Transcript: {found_id}, strand: {strand}, chromosome: {chrom}")
                print(f"  Variant type: {var_type}, CDS position: {pos1}"
                      + (f"_{pos2}" if pos2 else ""))

            info = self.gtf_parser.get_transcript_info(found_id)
            gene_name = info.get('gene_name', '-') if info else '-'

            total_len = sum(exon['end'] - exon['start'] + 1 for exon in exons)

            # wild-type CDS sequence (including the stop codon)
            wt_cds_full = self.get_cds_sequence(found_id, include_utr=False)
            if verbose:
                print(f"  Transcript total length: {total_len} bp")
                print(f"  WT CDS length: {len(wt_cds_full)} bp")
                if len(wt_cds_full) > 0:
                    print(f"  WT CDS first 60bp: {wt_cds_full[:60]}")
                    print(f"  WT CDS last 60bp: {wt_cds_full[-60:]}")

            # translate the wild-type sequence
            wt_protein, wt_cds_translated = self.translator.translate(wt_cds_full)
            if verbose:
                print(f"  WT protein length: {len(wt_protein)} aa")
                if len(wt_protein) > 0:
                    print(f"  WT protein first 30aa: {wt_protein[:30]}")
                    if len(wt_protein) > 30:
                        print(f"  WT protein last 30aa: {wt_protein[-30:]}")
                    if wt_protein.endswith('*'):
                        print("  ✓ WT protein ends with a stop codon")
                    else:
                        print("  ⚠ WT protein does not end with a stop codon")

            # CDS+3'UTR sequence used for applying the variant
            mut_cds_with_utr = self.get_cds_sequence(found_id, include_utr=True)
            if verbose:
                print(f"  Mutant CDS+3UTR length: {len(mut_cds_with_utr)} bp")

            mut_cds_full, _, _, _ = self.apply_variant_to_sequence(mut_cds_with_utr, hgvs)
            if verbose:
                print(f"  Mutant CDS+3UTR length (after variant): {len(mut_cds_full)} bp")

            # translate the mutant sequence
            mut_protein, mut_cds_translated = self.translator.translate(mut_cds_full)
            if verbose:
                print(f"  Mutant protein length: {len(mut_protein)} aa")
                if len(mut_protein) > 0:
                    print(f"  Mutant protein first 30aa: {mut_protein[:30]}")
                    if len(mut_protein) > 30:
                        print(f"  Mutant protein last 30aa: {mut_protein[-30:]}")

            hgvsp = self.get_protein_change(wt_protein, mut_protein,
                                            frameshift=self.is_frameshift_variant(hgvs))
            if verbose:
                print(f"  Protein change: {hgvsp}")

            nmd_class = self.classify_nmd(found_id, wt_protein, mut_protein,
                                          wt_cds_full, mut_cds_full, hgvs)
            if verbose:
                print(f"  NMD class: {nmd_class}")

            try:
                vcf_result = self.get_vcf_info(hgvs, verbose)
            except Exception as e:
                if verbose:
                    print(f"  VCF conversion failed: {e}")
                vcf_result = {
                    "chromosome": "",
                    "position": "",
                    "ref": "",
                    "alt": ""
                }

            return {
                "input_hgvs": hgvs,
                "gene_name": gene_name,
                "hgvsc": hgvs,
                "hgvsp": hgvsp if hgvsp else "-",
                "vcf_info": vcf_result,
                "wildtype_cds": wt_cds_translated,
                "wildtype_protein": wt_protein,
                "mutant_cds": mut_cds_translated,
                "mutant_protein": mut_protein,
                "nmder": nmd_class
            }
        except Exception as e:
            if verbose:
                print(f"  Error: {e}")
                import traceback
                traceback.print_exc()
            return self._empty_result(hgvs)


def hgvs_to_json_local(hgvs: str, gtf_file: str, fasta_file: str,
                       verbose: bool = False, force_reparse: bool = False,
                       cache_dir: str = ".cache") -> Dict:
    """Local conversion: parse GTF/genome FASTA, HGVS -> JSON."""
    parser = GTFExonParser(gtf_file, cache_dir, force_reparse)
    fasta_reader = FastaReader(fasta_file)
    converter = HGVSConverter(parser, fasta_reader)
    return converter.convert(hgvs, verbose)


# ===========================================================================
# Command-line entry point (dispatched by sertool.py nmdfs)
# ===========================================================================

def _safe_name(query: str) -> str:
    """Query string cleaned up for use as a directory / file name."""
    name = re.sub(r'[^\w.\-]+', '_', query).strip('._')
    return name or 'query'


def _resolve_output(output: str, query: str, multi: bool) -> str:
    """Return the JSON path for one query.

    If --output ends with .json it is used as the file path directly (only
    valid for a single query). Otherwise --output is a directory, and each
    query gets its own subfolder named after the query:
        <output>/<safe_query>/<safe_query>.json
    """
    if output.lower().endswith('.json'):
        if multi:
            sys.exit("Error: --output FILE is only valid for a single HGVS; "
                     "pass an output directory (e.g. --output ./Result) for a list")
        return output
    folder = os.path.join(output, _safe_name(query))
    return os.path.join(folder, _safe_name(query) + '.json')


def _write_json(result, output_path, quiet=False):
    output_dir = os.path.dirname(output_path)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    with open(output_path, 'w', encoding='utf-8') as f:
        json.dump(result, f, indent=2, ensure_ascii=False)
    if not quiet:
        print("\n" + "=" * 60)
        print("Output result:")
        print("=" * 60)
        print(json.dumps(result, indent=2, ensure_ascii=False))
    print(f"✓ Written to: {output_path}")


def _collect_queries(positional, input_file):
    """Combine positional HGVS arguments and --input FILE entries."""
    queries = list(positional)
    if input_file:
        with open(input_file, encoding='utf-8') as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('#'):
                    queries.append(line)
    # de-duplicate while keeping order
    seen = set()
    unique = []
    for q in queries:
        if q not in seen:
            seen.add(q)
            unique.append(q)
    return unique


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Offline HGVS annotation pipeline: GTF/genome FASTA -> "
                    "sequence extraction -> NMD classification -> JSON "
                    "(fully self-contained, no external folders)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Input: one or more HGVS strings as positional arguments and/or "
            "a file of HGVS entries (one per line, '#' for comments).\n"
            "Output: --output DIR (default ./Result) -> one subfolder per "
            "query named after the query, each holding <query>.json; or "
            "--output FILE.json for a single query.\n\n"
            "Reference data auto-management:\n"
            "  Stored in the package's own data/ directory. At run time the\n"
            "  tool checks for the needed files and, if missing, asks whether\n"
            "  to download them from the official sources\n"
            "  (NM_*/NR_* -> RefSeq; everything else -> GENCODE v49).\n"
            "  --download skips the question; --gtf/--fasta point at existing\n"
            "  files (both required); --data-dir changes the location. The\n"
            "  first conversion of a new GTF builds a parse cache\n"
            "  (--cache-dir, default: .cache next to the reference FASTA);\n"
            "  later runs load instantly.\n"
            "Dependency: python package pyfaidx (pip install pyfaidx)")
    )
    parser.add_argument("hgvs", nargs="*",
                        help="HGVS mutation description(s), e.g. NM_033486.3:c.1521G>T")
    parser.add_argument("--input", "-i", metavar="FILE",
                        help="file with HGVS entries, one per line ('#' = comment); "
                             "may be combined with positional HGVS arguments")
    parser.add_argument("--output", default="./Result",
                        help="output directory (default ./Result): each query gets "
                             "a subfolder named after the query; or a .json file "
                             "path for a single query")
    parser.add_argument("--gtf", help="GTF file path (with --fasta; overrides auto-download)")
    parser.add_argument("--fasta", help="genome FASTA path (with --gtf; overrides auto-download)")
    parser.add_argument("--data-dir", default=None,
                        help="reference data directory (default: the package's data/ dir)")
    parser.add_argument("--download", action="store_true",
                        help="download missing reference files without asking")
    parser.add_argument("--verbose", "-v", action="store_true", help="verbose output")
    parser.add_argument("--force-reparse", action="store_true", help="force GTF re-parsing")
    parser.add_argument("--cache-dir", default=None,
                        help="GTF parse cache directory (default: .cache next to the reference FASTA)")

    args = parser.parse_args(argv)

    queries = _collect_queries(args.hgvs, args.input)
    if not queries:
        parser.error("provide at least one HGVS (positional or via --input FILE)")
    multi = len(queries) > 1
    if multi and args.output.lower().endswith('.json'):
        sys.exit("Error: --output FILE is only valid for a single HGVS; "
                 "pass an output directory (e.g. --output ./Result) for a list")

    data_dir = args.data_dir or _default_data_dir()
    refs = ensure_references(queries, data_dir, args.download,
                             args.gtf, args.fasta)

    logger, log_file = setup_logger('nmdfs')
    total_start = time.time()
    logger.info("=" * 60)
    logger.info("FULL PROCESS STARTED (SERtool)")
    logger.info(f"Input: {args.input if args.input else ', '.join(queries)}")
    logger.info(f"Tasks: {len(queries)} HGVS quer{'y' if len(queries) == 1 else 'ies'}")
    if args.gtf or args.fasta:
        ref_desc = f"custom (--gtf {args.gtf}, --fasta {args.fasta})"
    else:
        ref_desc = "RefSeq GRCh38 (NM_*/NR_*), GENCODE v49 (everything else)"
    logger.info(f"Reference: {ref_desc}")
    logger.info(f"Output Directory: {args.output}")
    logger.info("-" * 50)

    cprint(f"\nStarting {len(queries)} task(s)...", 'warn')

    converters = {}
    results = []
    failures = 0
    total = len(queries)
    for idx, hgvs in enumerate(queries, 1):
        key = 'custom' if (args.gtf or args.fasta) else _ref_key(hgvs)
        if key not in converters:
            gtf, fasta = refs[key]
            cache_dir = args.cache_dir or os.path.join(
                os.path.dirname(os.path.abspath(fasta)), '.cache')
            gtf_parser = GTFExonParser(gtf, cache_dir, args.force_reparse)
            fasta_reader = FastaReader(fasta)
            converters[key] = HGVSConverter(gtf_parser, fasta_reader)
        logger.info("\n" + "-" * 50)
        logger.info(f"Task: '{hgvs}'")
        started = time.time()
        result = converters[key].convert(hgvs, args.verbose)
        duration = time.time() - started
        out_path = _resolve_output(args.output, hgvs, multi)
        _write_json(result, out_path, quiet=multi)
        ok = result.get('hgvsc') != '-'
        nmder = result.get('nmder', '?')
        results.append({'hgvs': hgvs, 'ok': ok, 'nmder': nmder, 'time': duration})
        if ok:
            cprint(f"✅ {hgvs} -> {nmder}  ({duration:.2f}s)", 'success')
            logger.info(f"Task '{hgvs}' completed!")
            logger.info(f"NMD class: {nmder}")
            logger.info(f"Duration: {duration:.2f}s")
            logger.info(f"JSON saved to: {out_path}")
        else:
            cprint(f"❌ {hgvs} -> conversion failed  ({duration:.2f}s)", 'error')
            failures += 1
        if multi:
            status = 'ok' if ok else 'FAILED'
            print(f"[{idx}/{total}] {hgvs}: {status}")

    total_duration = time.time() - total_start

    logger.info("\n" + "=" * 60)
    logger.info("ALL TASKS COMPLETED")
    logger.info(f"Total Duration: {total_duration:.2f}s")
    logger.info(f"Results saved in: {args.output}")
    for r in results:
        logger.info(f"Task: {r['hgvs']} | NMD: {r['nmder']} | Time: {r['time']:.2f}s")
    logger.info(f"Full log saved to: {log_file}")
    logger.info("=" * 60)

    cprint("Summary:", 'warn')
    if results:
        query_w = max([len(r['hgvs']) for r in results] + [5])
        nmd_w = max([len(str(r['nmder'])) for r in results] + [3])
        cprint(f"  {'Query':<{query_w}}  {'NMD':<{nmd_w}}   Time (s)", 'white')
        cprint(f"  {'-' * query_w}  {'-' * nmd_w}  --------", 'dim')
        for r in results:
            mark = '' if r['ok'] else ' (FAILED)'
            cprint(f"  {r['hgvs']:<{query_w}}  {r['nmder']:<{nmd_w}}   "
                   f"{r['time']:>8.2f}{mark}", 'success' if r['ok'] else 'error')
    cprint(f"Full log saved to: {log_file}", 'white')
    return 0


if __name__ == "__main__":
    main()
