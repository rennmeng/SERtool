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
    whether to download them from the official sources. --species selects
    the species (default human):
      human (default): NM_*/NR_* -> RefSeq (GCF_000001405.40_GRCh38.p14)
                       everything else -> GENCODE v49 GRCh38 primary
                       assembly (EBI)
      mouse (--species mouse): NM_*/NR_* -> RefSeq (GCF_000001635.27_GRCm39)
                       everything else -> GENCODE vM36 GRCm39 primary
                       assembly (EBI)
  - downloaded once and reused forever; or provide existing files via
    --gtf/--fasta;
  - the first conversion of a new GTF builds a pickle cache stored next
    to the reference FASTA (<fasta_dir>/.cache); later conversions load
    instantly.

Output JSON fields:
  input_hgvs, gene_name, hgvsc, hgvsp, vcf_info,
  reference_cds, reference_protein, alternative_cds, alternative_protein, nmder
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
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from ser_common import cprint, setup_logger

# pyfaidx is imported lazily inside FastaReader: --help and reference-data
# management work without it; the conversion itself needs it.

# ===========================================================================
# Reference data registry and auto-management (package-internal data/ dir:
# detect -> ask -> download from official sources)
# ===========================================================================

DATA_DIR_NAME = 'data'

GENCODE_SET = {
    'kind': 'GENCODE',
    'assembly': 'GRCh38',
    'label': 'GENCODE v49 GRCh38 primary assembly',
    'gtf_name': 'gencode.v49.primary_assembly.annotation.gtf.gz',
    'fasta_name': 'GRCh38.primary_assembly.genome.fa',
    'gtf_url': 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz',
    'fasta_url': 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.primary_assembly.genome.fa.gz',
    'approx_mb': 1000,   # gtf.gz ~50MB + genome ~3.3GB unpacked (~1GB download)
}
REFSEQ_SET = {
    'kind': 'RefSeq',
    'assembly': 'GRCh38',
    'label': 'RefSeq GRCh38.p14 (GCF_000001405.40)',
    'gtf_name': 'GCF_000001405.40_GRCh38.p14_genomic.gtf.gz',
    'fasta_name': 'GCF_000001405.40_GRCh38.p14_genomic.fna',
    'gtf_url': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz',
    'fasta_url': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz',
    'approx_mb': 1000,   # gtf.gz ~40MB + genome ~3.3GB unpacked (~1GB download)
}
MOUSE_GENCODE_SET = {
    'kind': 'GENCODE',
    'assembly': 'GRCm39',
    'label': 'GENCODE vM36 GRCm39 primary assembly',
    'gtf_name': 'gencode.vM36.primary_assembly.annotation.gtf.gz',
    'fasta_name': 'GRCm39.primary_assembly.genome.fa',
    'gtf_url': 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.primary_assembly.annotation.gtf.gz',
    'fasta_url': 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz',
    'approx_mb': 850,    # gtf.gz ~37MB + genome ~2.7GB unpacked (~800MB download)
}
MOUSE_REFSEQ_SET = {
    'kind': 'RefSeq',
    'assembly': 'GRCm39',
    'label': 'RefSeq GRCm39 (GCF_000001635.27)',
    'gtf_name': 'GCF_000001635.27_GRCm39_genomic.gtf.gz',
    'fasta_name': 'GCF_000001635.27_GRCm39_genomic.fna',
    'gtf_url': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.27_GRCm39/GCF_000001635.27_GRCm39_genomic.gtf.gz',
    'fasta_url': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.27_GRCm39/GCF_000001635.27_GRCm39_genomic.fna.gz',
    'approx_mb': 900,    # gtf.gz ~35MB + genome ~2.7GB unpacked (~850MB download)
}
REFERENCE_SETS = {
    'human': {'refseq': REFSEQ_SET, 'gencode': GENCODE_SET},
    'mouse': {'refseq': MOUSE_REFSEQ_SET, 'gencode': MOUSE_GENCODE_SET},
}


def _default_data_dir() -> str:
    """The package-internal data/ directory (next to sertool.py)."""
    return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        DATA_DIR_NAME)


def _download(url: str, dest_path: str) -> None:
    """Streamed download with a tqdm progress bar (stdlib + tqdm only).

    The file is written to a .part side file first and moved into place only
    after the download completes, so an interrupted download never leaves a
    truncated file at the final path.
    """
    import urllib.request

    print(f"  Downloading: {url}")
    req = urllib.request.urlopen(url, timeout=120)
    total = int(req.headers.get('Content-Length') or 0)
    done = 0
    part_path = dest_path + '.part'
    try:
        with open(part_path, 'wb') as f, tqdm(total=total or None, unit='B',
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
    except BaseException:
        try:
            os.remove(part_path)
        except OSError:
            pass
        raise
    finally:
        req.close()
    os.replace(part_path, dest_path)


def _gunzip(src_path: str, dest_path: str) -> None:
    """Streamed gzip decompression with a tqdm progress bar.

    Written to a .part side file and moved into place only after the
    extraction completes (atomic, like _download).
    """
    print(f"  Extracting: {src_path} -> {dest_path}")
    part_path = dest_path + '.part'
    # the compressed size is not the decompressed total; show bytes processed
    # without a percentage rather than a wrong total
    try:
        with gzip.open(src_path, 'rb') as src, open(part_path, 'wb') as dst, \
                tqdm(total=None, unit='B', unit_scale=True, unit_divisor=1024,
                     desc='  Extracting', ncols=90, leave=True) as bar:
            while True:
                chunk = src.read(1 << 20)
                if not chunk:
                    break
                dst.write(chunk)
                bar.update(len(chunk))
    except BaseException:
        try:
            os.remove(part_path)
        except OSError:
            pass
        raise
    os.replace(part_path, dest_path)


def _ref_key(hgvs: str) -> str:
    """Reference set for a transcript: NM_*/NR_* -> RefSeq, else GENCODE."""
    return 'refseq' if hgvs.startswith(('NM_', 'NR_')) else 'gencode'


def _ensure_one(spec: Dict, data_dir: str, download: bool) -> Tuple[str, str]:
    """Check one reference set in data/, ask/download if missing."""
    label = spec['kind']
    os.makedirs(data_dir, exist_ok=True)
    gtf_path = os.path.join(data_dir, spec['gtf_name'])
    fasta_path = os.path.join(data_dir, spec['fasta_name'])

    if os.path.exists(gtf_path) and os.path.exists(fasta_path):
        print(f"  ✓ {label} reference files ready ({data_dir})")
        return gtf_path, fasta_path

    print(f"  ✗ {label} {spec['assembly']} reference files not found:")
    print(f"    {gtf_path}")
    print(f"    {fasta_path}")

    if not download:
        if not sys.stdin.isatty():
            sys.exit("Error: cannot confirm the download in a non-interactive "
                     "environment. Re-run with --download, or provide existing "
                     "files via --gtf/--fasta.")
        ans = input(f"  Download the {label} {spec['assembly']} reference "
                    f"files now (~{spec['approx_mb']} MB, downloaded once "
                    f"and reused)? [Y/n]: ")
        if ans.strip().lower() in ('n', 'no'):
            sys.exit("Error: reference files were not fetched. Re-run with "
                     "--download to download them, or provide existing files "
                     "via --gtf/--fasta.")

    print(f"  Downloading {label} reference files (one-time step)...")
    _download(spec['gtf_url'], gtf_path)
    _download(spec['fasta_url'], fasta_path + '.gz')
    try:
        _gunzip(fasta_path + '.gz', fasta_path)
    except BaseException:
        # do not leave the downloaded archive behind after a failed extraction
        try:
            os.remove(fasta_path + '.gz')
        except OSError:
            pass
        raise
    os.remove(fasta_path + '.gz')
    print(f"  ✓ Reference files ready: {data_dir}")
    return gtf_path, fasta_path


def ensure_references(queries: List[str], data_dir: str, download: bool = False,
                      gtf_override: Optional[str] = None,
                      fasta_override: Optional[str] = None,
                      species: str = 'human') -> Dict[str, Tuple[str, str]]:
    """Make sure reference files are ready for all queries.

    species selects the reference registry ('human' or 'mouse'). Returns
    {key: (gtf, fasta)} where key is 'custom' when --gtf/--fasta were
    given, otherwise 'refseq' / 'gencode' for the sets actually needed by
    the query list (NM_*/NR_* -> RefSeq, everything else -> GENCODE).
    """
    if gtf_override or fasta_override:
        if not (gtf_override and fasta_override):
            sys.exit("Error: --gtf and --fasta must be provided together")
        return {'custom': (gtf_override, fasta_override)}

    sets = REFERENCE_SETS[species]
    refs: Dict[str, Tuple[str, str]] = {}
    for key in sorted({_ref_key(q) for q in queries}):
        refs[key] = _ensure_one(sets[key], data_dir, download)
    return refs


# ===========================================================================
# GTF / FASTA parsing and local conversion
# ===========================================================================

# bump whenever the parsed GTF cache layout changes so old pickle caches are
# not reused across incompatible versions
GTF_CACHE_VERSION = 2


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
        key = f"{self.gtf_file}_{mtime}_{size}_v{GTF_CACHE_VERSION}"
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
            if data.get('cache_version') != GTF_CACHE_VERSION:
                return False
            self.transcript_exons = defaultdict(list)
            self.transcript_exons.update(data['exons'])
            self.transcript_info = data['info']
            self.gtf_format = data.get('gtf_format', 'unknown')
            # cached exons may predate the coordinate-order fallback; apply
            # the same ordering here so caches behave like fresh parses
            for tid, exons in self.transcript_exons.items():
                if exons and all(e['exon_number'] == 0 for e in exons):
                    strand = exons[0].get('strand', '+')
                    exons.sort(key=lambda x: x['start'], reverse=strand == '-')
            return True
        except Exception as e:
            print(f"  Cache load failed: {e}")
            return False

    def _save_to_cache(self):
        cache_path = self._get_cache_path()
        try:
            data = {
                'cache_version': GTF_CACHE_VERSION,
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
                    prev = self.transcript_info[transcript_id]['start_codon']
                    if prev is None:
                        self.transcript_info[transcript_id]['start_codon'] = {
                            'start': start,
                            'end': end,
                            'frame': frame
                        }
                    else:
                        prev['start'] = min(prev['start'], start)
                        prev['end'] = max(prev['end'], end)
                elif feature == 'stop_codon':
                    prev = self.transcript_info[transcript_id]['stop_codon']
                    if prev is None:
                        self.transcript_info[transcript_id]['stop_codon'] = {
                            'start': start,
                            'end': end,
                            'frame': frame
                        }
                    else:
                        prev['start'] = min(prev['start'], start)
                        prev['end'] = max(prev['end'], end)

        for tid in self.transcript_exons:
            exons = self.transcript_exons[tid]
            exons.sort(key=lambda x: x['exon_number'])
            # a missing exon_number makes every entry 0 and keeps the file's
            # raw order; on a minus-strand transcript that order is usually
            # genomic ascending, i.e. backwards — fall back to coordinates
            if all(e['exon_number'] == 0 for e in exons):
                strand = exons[0].get('strand', '+')
                exons.sort(key=lambda x: x['start'], reverse=strand == '-')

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
        # canonical chromosome name (1..22, X, Y, M) -> FASTA key, so
        # chr1 / 1 / NC_000001.11 refer to the same sequence
        self._chrom_alias: Dict[str, str] = {}
        for key in self.fasta.keys():
            canon = self._canonical_chrom(key)
            if canon and canon not in self._chrom_alias:
                self._chrom_alias[canon] = key

    @staticmethod
    def _canonical_chrom(name: str) -> Optional[str]:
        """Map chr1 / 1 / NC_000001.11 / chrX / X / MT to one label."""
        s = name.strip()
        if s.startswith('chr'):
            s = s[3:]
        m = re.match(r'^NC_(\d+)(?:\.\d+)?$', s)
        if m:
            num = int(m.group(1))
            if 1 <= num <= 22:
                return str(num)
            if num == 23:
                return 'X'
            if num == 24:
                return 'Y'
            if num == 12920:
                return 'M'
            return None
        if s in ('M', 'MT'):
            return 'M'
        if s in ('X', 'Y') or re.match(r'^\d+$', s):
            return s
        return None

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
            canon = self._canonical_chrom(chrom)
            if canon and canon in self._chrom_alias:
                alt_names.insert(0, self._chrom_alias[canon])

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

        # if no stop codon was hit, the loop already covered every complete
        # codon; nothing more to check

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
            '*': 'Ter', 'X': 'Xaa', 'U': 'Sec', 'O': 'Pyl'
        }
        return mapping.get(aa, aa)


class HGVSConverter:
    def __init__(self, gtf_parser: GTFExonParser, fasta_reader: FastaReader,
                 species_note: str = ''):
        self.gtf_parser = gtf_parser
        self.fasta_reader = fasta_reader
        self.translator = ProteinTranslator()
        # appended to transcript-not-found errors; non-empty for non-human
        # species so a human transcript id gets an actionable hint
        self.species_note = species_note

    def parse_hgvs(self, hgvs: str) -> Tuple[str, str, int, Optional[int], Optional[str]]:
        patterns = [
            r'^([^:]+):c\.(\d+)(?:_(\d+))?(delins|del|dup|ins)(.*)$',
            r'^([^:]+):c\.(\d+)([A-Za-z])>([A-Za-z])$',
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
                else:
                    transcript_id = groups[0]
                    pos1 = int(groups[1])
                    var_type = '>'
                    pos2 = None
                    var_seq = groups[3]
                if var_seq is not None:
                    var_seq = var_seq.upper().replace('U', 'T')
                if var_type in ('ins', 'delins'):
                    if not var_seq:
                        raise ValueError(
                            f"Inserted sequence missing in {hgvs}")
                    if not re.fullmatch(r'[ACGTNRYSWKMBDHV]+', var_seq):
                        raise ValueError(
                            f"Invalid nucleotide sequence in {hgvs}: {var_seq}")
                elif var_type in ('del', 'dup') and var_seq is not None:
                    if not re.fullmatch(r'[ACGTNRYSWKMBDHV]+', var_seq):
                        raise ValueError(
                            f"Invalid nucleotide sequence in {hgvs}: {var_seq}")
                return transcript_id, var_type, pos1, pos2, var_seq

        raise ValueError(f"Invalid HGVS format: {hgvs}")

    def _remove_version(self, transcript_id: str) -> str:
        return re.sub(r'\.\d+$', '', transcript_id)

    def _find_transcript(self, transcript_id: str) -> Tuple[Optional[str], bool]:
        exons = self.gtf_parser.get_exons(transcript_id)
        if exons:
            return transcript_id, False

        # the query may be versioned or not; the GTF may store a different
        # or versionless id (e.g. query NM_000546.5, GTF NM_000546.6) —
        # always fall back by base id
        base_id = self._remove_version(transcript_id)
        exons = self.gtf_parser.get_exons(base_id)
        if exons:
            return base_id, base_id != transcript_id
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
            raise ValueError(f"Transcript {transcript_id} not found{self.species_note}")

        exons = self.gtf_parser.get_exons(found_id)
        if not exons:
            raise ValueError(f"Transcript {found_id} not found{self.species_note}")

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
            raise ValueError(f"Transcript {transcript_id} not found{self.species_note}")

        exons = self.gtf_parser.get_exons(found_id)
        if not exons:
            raise ValueError(f"Transcript {found_id} not found{self.species_note}")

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
            # a custom GTF may have no stop_codon feature and already include
            # the stop codon in CDS; do not append three more bases then
            if cdna_cds_end and not stop_codon:
                cds_guess = self.get_transcript_sequence(
                    found_id, cdna_cds_start, cdna_cds_end)
                if len(cds_guess) >= 3 and cds_guess[-3:].upper() in (
                        'TAA', 'TAG', 'TGA'):
                    return cds_guess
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

        if not (0 <= start_idx <= end_idx < len(seq)):
            raise ValueError(
                f"Variant position {pos1}-{pos2} outside the sequence "
                f"(length {len(seq)}): {hgvs}")

        if var_type == '>':
            m = re.match(r'^[^:]+:c\.(\d+)([A-Za-z])>', hgvs)
            if not m:
                raise ValueError(f"Invalid substitution format: {hgvs}")
            if seq[start_idx].upper() != m.group(2).upper():
                raise ValueError(
                    f"Reference base mismatch at c.{m.group(1)}: HGVS says "
                    f"{m.group(2)}, reference has {seq[start_idx]}: {hgvs}")

        if var_type in ('del', 'dup') and var_seq:
            ref_part = seq[start_idx:end_idx + 1].upper()
            if var_seq.upper() != ref_part:
                raise ValueError(
                    f"Reference sequence mismatch at c.{pos1}"
                    f"{'_' + str(pos2) if pos2 else ''}{var_type}: HGVS says "
                    f"{var_seq}, reference has {ref_part}: {hgvs}")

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

        elif var_type == 'delins':
            mutant = seq[:start_idx] + var_seq + seq[end_idx + 1:]
            return mutant, 'delins', start_idx, end_idx

        elif var_type == '>':
            mutant = seq[:start_idx] + var_seq + seq[start_idx + 1:]
            return mutant, 'sub', start_idx, start_idx

        else:
            raise ValueError(f"Unsupported variant type: {var_type}")

    def _affected_end(self, hgvs: str) -> Optional[int]:
        """Last reference CDS nucleotide the variant touches.

        For insertions the inserted bases have no reference span; the change
        acts at the boundary after pos1, so pos1 is returned.
        """
        _, var_type, pos1, pos2, _ = self.parse_hgvs(hgvs)
        if var_type == 'ins':
            return pos1
        return pos2 if pos2 is not None else pos1

    def is_frameshift_variant(self, hgvs: str) -> bool:
        """True if the nucleotide change shifts the reading frame.

        A substitution never shifts. An indel shifts when the net length
        change is not a multiple of 3.
        """
        _, var_type, pos1, pos2, var_seq = self.parse_hgvs(hgvs)
        if var_type == '>':
            return False
        if var_type == 'ins':
            length = len(var_seq or '')
        elif var_type == 'delins':
            deleted = (pos2 - pos1 + 1) if pos2 else 1
            length = len(var_seq or '') - deleted
        elif pos2:
            length = pos2 - pos1 + 1
        else:
            length = 1
        return length % 3 != 0

    def get_protein_change(self, wt_protein: str, mut_protein: str,
                           frameshift: Optional[bool] = None,
                           affected_end: Optional[int] = None,
                           cds_aa_len: Optional[int] = None,
                           stop_premature: Optional[bool] = None,
                           ref_codon_range: Optional[Tuple[int, int]] = None,
                           var_is_ins: bool = False,
                           var_is_dup: bool = False) -> str:
        """HGVS p. notation for the change, exact for in-frame variants.

        frameshift: whether the nucleotide change shifts the reading frame
        (see is_frameshift_variant). When omitted it is inferred from the
        proteins: a frameshift never re-aligns after the changed site, an
        in-frame change does.
        affected_end: the last reference CDS nucleotide the variant touches
        (pos2, or pos1 for insertions). Used to tell a stop-loss / extension
        (the change reaches the stop codon) from an insertion strictly
        between the last residue and the stop codon, which keeps its
        ins/dup naming.
        """
        if wt_protein == mut_protein:
            return "p.="

        if not mut_protein:
            return "p.?"

        three = self.translator.get_amino_acid_three_letter
        min_len = min(len(wt_protein), len(mut_protein))

        # common prefix and common suffix locate the changed segment exactly,
        # even when the changed codons span two residues. A premature stop
        # introduced by the variant must not be aligned with the wild-type
        # natural stop: exclude the mutant trailing '*' from the suffix so
        # that it stays inside the replaced segment (delins ...Ter)
        prefix = 0
        while prefix < min_len and wt_protein[prefix] == mut_protein[prefix]:
            prefix += 1
        mut_cmp = mut_protein
        if stop_premature and mut_protein.endswith('*') and prefix < len(mut_protein) \
                and mut_protein[prefix] != '*':
            mut_cmp = mut_protein[:-1]
        suffix = 0
        while (suffix < min(len(wt_protein), len(mut_cmp)) - prefix
               and wt_protein[len(wt_protein) - 1 - suffix]
               == mut_cmp[len(mut_cmp) - 1 - suffix]):
            suffix += 1

        wt_seg = wt_protein[prefix:len(wt_protein) - suffix]
        mut_seg = mut_protein[prefix:len(mut_cmp) - suffix]
        if stop_premature and mut_protein.endswith('*') and mut_cmp != mut_protein:
            mut_seg += '*'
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
            # an immediate stop at the changed residue is a nonsense
            # substitution (HGVS: p.Tyr4Ter, not p.Tyr4TerfsTer1)
            if prefix < len(mut_protein) and mut_protein[prefix] == '*':
                return f"p.{wt_aa_3}{pos}Ter"
            mut_aa_3 = three(mut_protein[prefix]) if prefix < len(mut_protein) else '-'
            stop_pos = mut_protein.find('*', prefix)
            # a frameshift starting at the natural stop position itself
            # (extension into the 3'UTR) is an extension per HGVS
            # (p.TerNNNXaaextTerMM); upstream frameshifts stay fsTer
            wt_stop_idx = wt_protein.find('*')
            if cds_aa_len is not None and wt_stop_idx != -1 and prefix >= wt_stop_idx:
                ext = stop_pos - wt_stop_idx if stop_pos != -1 else None
                if ext:
                    return (f"p.Ter{wt_stop_idx + 1}{mut_aa_3}"
                            f"extTer{ext}")
                return f"p.Ter{wt_stop_idx + 1}{mut_aa_3}extTer?"
            # frameshift, even when the new stop lies in the 3'UTR (HGVS:
            # changes shifting the frame are fs, whatever happened to the
            # natural stop); the number counts the changed residue as codon 1
            # through the new stop
            if stop_pos != -1:
                fs_length = stop_pos - prefix + 1
                if fs_length > 0:
                    return f"p.{wt_aa_3}{pos}{mut_aa_3}fsTer{fs_length}"
            return f"p.{wt_aa_3}{pos}{mut_aa_3}fsTer?"

        # --- in-frame change: exact HGVS naming -------------------------
        # insertion or delins that introduces a premature stop inside the
        # inserted sequence: the reference range comes from the DNA variant
        # (pos1/pos2 mapped to codons), never extended to the wild-type
        # natural stop; the inserted tail (up to and including the new Ter)
        # comes from the actual mutant protein, so frame and junction are
        # always correct. This branch runs BEFORE the generic nonsense /
        # stop-gain logic so a coinciding prefix cannot swallow the variant
        # (ref ABCDEFG*, replace codons 3-4 by CysTer -> mut ABC*: the
        # prefix would absorb Cys3 and mis-report p.Asp4Ter; the correct
        # HGVS is p.Cys3_Asp4delinsCysTer). HGVS examples:
        # p.(Pro46_Asn47insSerSerTer), p.(Pro578_Lys579delinsLeuTer)
        if (stop_premature and ref_codon_range and not var_is_dup
                and mut_protein.endswith('*')):
            first, last = ref_codon_range
            first = max(1, min(first, len(wt_protein)))
            # pure ins: the inserted residues start right after the left
            # flank (mut index first); delins: they start at the first
            # replaced residue (mut index first - 1)
            mut_start = first if var_is_ins else first - 1
            mut_stop_idx = mut_protein.find('*', mut_start)
            if mut_stop_idx == -1:
                mut_stop_idx = len(mut_protein) - 1
            mut_tail = mut_protein[mut_start:mut_stop_idx + 1]
            tail3 = ''.join(three(a) for a in mut_tail)
            if var_is_ins:
                # flanking reference codons around the insertion point
                last = min(max(last, first), len(wt_protein))
                return (f"p.{three(wt_protein[first - 1])}{first}_"
                        f"{three(wt_protein[last - 1])}{last}ins{tail3}")
            last = min(max(last, first), len(wt_protein))
            # a bare stop replacing the reference codon(s) is an immediate
            # termination (nonsense, p.XaaNNNTer), not delinsTer, whether one
            # or several codons were deleted; residues + Ter (e.g. CysTer)
            # stay delins
            if tail3 == 'Ter':
                return f"p.{three(wt_protein[first - 1])}{first}Ter"
            if first == last:
                return f"p.{three(wt_protein[first - 1])}{first}delins{tail3}"
            return (f"p.{three(wt_protein[first - 1])}{first}_"
                    f"{three(wt_protein[last - 1])}{last}delins{tail3}")

        # stop gained at the changed site: the first changed residue is the
        # new stop (nonsense, p.XaaNNNTer)
        if (prefix < len(mut_protein) and mut_protein[prefix] == '*'
                and wt_seg and wt_protein[prefix] != '*'):
            return f"p.{three(wt_seg[0])}{prefix + 1}Ter"

        if not wt_seg and not mut_seg:
            return "p.="

        # stop-loss / extension (HGVS: extension takes priority over fs and
        # delins): the variant reaches the natural stop codon and replaces
        # it with an amino acid. The new stop is counted from the original
        # stop position (p.TerNNNXaaextTerMM); extTer? when no new stop is
        # found. Works for delta == 0 (plain substitution of the stop) too.
        wt_stop_idx = wt_protein.find('*')
        stop_nt_start = wt_stop_idx * 3 + 1 if wt_stop_idx != -1 else None
        reaches_stop = affected_end is None or (
            stop_nt_start is not None and affected_end >= stop_nt_start)
        if (reaches_stop and wt_stop_idx != -1
                and prefix == wt_stop_idx and prefix < len(mut_protein)
                and mut_protein[prefix] != '*' and wt_protein.endswith('*')):
            if mut_protein.endswith('*'):
                ext = len(mut_protein) - 1 - prefix
                return f"p.Ter{wt_stop_idx + 1}{three(mut_protein[prefix])}extTer{ext}"
            return f"p.Ter{wt_stop_idx + 1}{three(mut_protein[prefix])}extTer?"

        if delta != 0 and wt_seg and mut_seg:
            # an in-frame delins spanning the segment: both sides changed.
            # (A delins whose inserted sequence carries a premature stop is
            # handled earlier via ref_codon_range, so the reference range is
            # never extended to the natural stop here.)
            head = (f"p.{three(wt_seg)}{prefix + 1}delins"
                    if len(wt_seg) == 1 else
                    f"p.{three(wt_seg[0])}{prefix + 1}_"
                    f"{three(wt_seg[-1])}{prefix + len(wt_seg)}delins")
            return head + ''.join(three(a) for a in mut_seg)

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
        if start == 0:
            # N-terminal insertion: represented as replacing the first
            # residue with the inserted residues plus itself
            return (f"p.{three(wt_protein[0])}1delins"
                    f"{''.join(three(a) for a in ins)}"
                    f"{three(wt_protein[0])}")
        left = wt_protein[start - 1] if start > 0 else '-'
        if start >= len(wt_protein):
            # C-terminal insertion into a wild type without a trailing stop
            # (protein truncated at the sequence end): replace the last
            # residue with itself plus the inserted residues
            return (f"p.{three(left)}{start}delins{three(left)}"
                    f"{''.join(three(a) for a in ins)}")
        right = wt_protein[start] if start < len(wt_protein) else '-'
        return (f"p.{three(left)}{start}_{three(right)}{start + 1}"
                f"ins{''.join(three(a) for a in ins)}")

    def _stop_relation(self, found_id: str, hgvs: str,
                       wt_protein: str, mut_protein: str,
                       wt_cds: str) -> Tuple[str, int, Optional[int], Optional[int]]:
        """Map the mutant stop codon onto the reference transcript.

        Returns (relation, stop_pos, cdna_stop_pos, native_stop_cdna).
        relation is:
          'none'       no stop codon found in the mutant sequence
          'native'     stop maps to the native stop position (including
                       in-frame indels that shift the protein length)
          'premature'  stop maps before the native stop
          'downstream' stop maps after the native stop (frameshift
                       readthrough into the 3'UTR, or stop-loss)
          'unknown'    transcript/CDS data unavailable for mapping
        """
        stop_pos = mut_protein.find('*')
        if stop_pos == -1:
            return 'none', -1, None, None

        exons = self.gtf_parser.get_exons(found_id)
        info = self.gtf_parser.get_transcript_info(found_id)
        if not exons or not info or not info.get('cds'):
            return 'unknown', stop_pos, None, None
        cdna_cds_start = self._get_cds_start_in_cdna(found_id)
        if cdna_cds_start == 0:
            return 'unknown', stop_pos, None, None

        _, var_type, pos1, pos2, var_seq = self.parse_hgvs(hgvs)
        # net nucleotide change of the variant; used to map a mutant-cDNA
        # coordinate back onto the reference transcript
        if var_type == 'del':
            net = -((pos2 - pos1 + 1) if pos2 else 1)
        elif var_type == 'dup':
            net = (pos2 - pos1 + 1) if pos2 else 1
        elif var_type == 'ins':
            net = len(var_seq or '')
        elif var_type == 'delins':
            deleted = (pos2 - pos1 + 1) if pos2 else 1
            net = len(var_seq or '') - deleted
        else:
            net = 0

        # The stop codon sits at mutant-CDS nucleotides stop_pos*3+1..+3.
        # Map its first base back onto the reference cDNA in three segments:
        # before the variant it is unchanged, inside the inserted stretch it
        # resolves to the variant start, downstream it shifts by the variant's
        # net length change.
        if var_type == 'ins':
            variant_start = region_start = pos1 + 1
            region_len = len(var_seq or '')
        elif var_type == 'dup':
            duplicated = (pos2 - pos1 + 1) if pos2 else 1
            variant_start = region_start = (pos2 if pos2 else pos1) + 1
            region_len = duplicated
        elif var_type == 'delins':
            variant_start = region_start = pos1
            region_len = len(var_seq or '')
        else:                                       # pure deletion / substitution
            variant_start, region_start, region_len = pos1, 0, 0
        mut_stop_nt = stop_pos * 3 + 1
        # note: a PTC inside a duplicated stretch maps back to the original
        # copied position (offset within the copy); for an insertion or
        # delins the inserted bases have no reference position and map to
        # the variant start (an approximation near exon boundaries)
        if mut_stop_nt < variant_start:
            ref_cds_pos = mut_stop_nt               # the stop codon starts before the variant
        elif mut_stop_nt < variant_start + region_len:
            if var_type == 'dup':
                ref_cds_pos = pos1 + (mut_stop_nt - variant_start)
            else:
                ref_cds_pos = region_start          # PTC created by the inserted bases
        else:
            ref_cds_pos = mut_stop_nt - net         # downstream: undo the net change
        cdna_stop_pos = max(1, cdna_cds_start + ref_cds_pos - 1)

        wt_stop_idx = wt_protein.find('*')
        if wt_stop_idx != -1:
            native_stop_cdna = cdna_cds_start + wt_stop_idx * 3
        else:
            native_stop_cdna = cdna_cds_start + max(len(wt_cds) - 3, 0)

        if cdna_stop_pos < native_stop_cdna:
            relation = 'premature'
        elif cdna_stop_pos == native_stop_cdna:
            relation = 'native'
        else:
            relation = 'downstream'
        return relation, stop_pos, cdna_stop_pos, native_stop_cdna

    def classify_nmd(self, transcript_id: str, wt_protein: str, mut_protein: str,
                     wt_cds: str, mut_cds: str, hgvs: str) -> str:
        stop_pos = mut_protein.find('*')
        if stop_pos == -1:
            return "Express"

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

        relation, stop_pos, cdna_stop_pos, _ = self._stop_relation(
            found_id, hgvs, wt_protein, mut_protein, wt_cds)
        # native stop (including in-frame indels that shift the protein
        # length) means no new termination codon was created; downstream
        # stops (frameshift readthrough into the 3'UTR, stop-loss) are still
        # classified by their exon position below, so a last-exon readthrough
        # stop is NMDER3 rather than Express
        if relation in ('none', 'native'):
            return "Express"
        if relation == 'unknown' or cdna_stop_pos is None:
            return "NMD_target"

        if stop_pos < 50:
            return "NMDER1"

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

        exon = exons[exon_idx]
        if strand == '+':
            dist_to_donor = exon['end'] - genomic_stop_pos
        else:
            dist_to_donor = genomic_stop_pos - exon['start']

        if exon_idx == len(exons) - 2 and dist_to_donor <= 50:
            return "NMDER3"

        # NMD rule 2 (as in the original Perl implementation): the exon
        # containing the PTC is longer than 400 nt and the PTC starts more
        # than 400 nt upstream of the exon's 3' end (splice donor); both
        # distances are measured within the exon, never across the intron.
        # The penultimate-exon boundary rule below uses the same inclusive
        # <= 50 nt convention as the Perl plugin.
        exon_len = exon['end'] - exon['start'] + 1
        if exon_len > 400 and dist_to_donor > 400:
            return "NMDER2"

        return "NMD_target"

    def get_vcf_info(self, hgvs: str, verbose: bool = False) -> Dict:
        transcript_id, var_type, pos1, pos2, var_seq = self.parse_hgvs(hgvs)

        found_id, version_removed = self._find_transcript(transcript_id)
        if not found_id:
            raise ValueError(f"Transcript {transcript_id} not found{self.species_note}")

        cdna_cds_start = self._get_cds_start_in_cdna(found_id)
        if cdna_cds_start == 0:
            raise ValueError("Cannot compute the CDS start position in cDNA")

        cdna_pos1 = cdna_cds_start + pos1 - 1
        cdna_pos2 = cdna_cds_start + (pos2 if pos2 else pos1) - 1

        exons = self.gtf_parser.get_exons(found_id)
        if not exons:
            raise ValueError(f"Transcript {found_id} not found{self.species_note}")

        chrom = exons[0]['chrom']
        strand = exons[0]['strand']

        chrom_clean = chrom[3:] if chrom.startswith('chr') else chrom

        if var_type == 'del':
            end_pos = pos2 if pos2 else pos1
            cdna_end_pos = cdna_cds_start + end_pos - 1

            cdna_seq = self.get_transcript_sequence(found_id, cdna_pos1, cdna_end_pos)

            _, genomic_pos_start, _ = self.cdna_to_genomic(found_id, cdna_pos1)
            _, genomic_pos_end, _ = self.cdna_to_genomic(found_id, cdna_end_pos)

            ref_start = min(genomic_pos_start, genomic_pos_end)
            ref_end = max(genomic_pos_start, genomic_pos_end)

            if ref_end - ref_start + 1 != cdna_end_pos - cdna_pos1 + 1:
                raise ValueError(
                    "The deletion spans a splice junction; VCF conversion "
                    "is not supported for variants crossing exons")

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
                # deletion at the very start of the chromosome: anchor on
                # the base after the deleted segment instead ('-' is not a
                # valid VCF allele)
                next_base = self.fasta_reader.fetch_base(chrom, ref_end + 1)
                ref_allele = ref_seq + next_base
                alt_allele = next_base
                vcf_pos = ref_start

        elif var_type == 'dup':
            end_pos = pos2 if pos2 else pos1
            cdna_end_pos = cdna_cds_start + end_pos - 1

            _, genomic_pos_start, _ = self.cdna_to_genomic(found_id, cdna_pos1)
            _, genomic_pos_end, _ = self.cdna_to_genomic(found_id, cdna_end_pos)

            ref_start = min(genomic_pos_start, genomic_pos_end)
            ref_end = max(genomic_pos_start, genomic_pos_end)

            if ref_end - ref_start + 1 != cdna_end_pos - cdna_pos1 + 1:
                raise ValueError(
                    "The duplication spans a splice junction; VCF conversion "
                    "is not supported for variants crossing exons")

            ref_seq = self.fasta_reader.fetch_sequence(chrom, ref_start, ref_end)

            ref_allele = ref_seq
            alt_allele = ref_seq + ref_seq
            vcf_pos = ref_start

        elif var_type == 'ins':
            if not var_seq:
                raise ValueError("Insertion requires a sequence")

            _, genomic_pos, _ = self.cdna_to_genomic(found_id, cdna_pos1)
            _, genomic_pos_next, _ = self.cdna_to_genomic(found_id, cdna_pos1 + 1)

            if abs(genomic_pos_next - genomic_pos) != 1:
                raise ValueError(
                    "The insertion site falls at a splice junction; VCF "
                    "conversion is not supported for insertions crossing exons")

            # the inserted bases sit between the two mapped positions; the
            # VCF anchor is the lower genomic one
            anchor_pos = min(genomic_pos, genomic_pos_next)

            current_base = self.fasta_reader.fetch_base(chrom, anchor_pos)

            if strand == '-':
                var_seq_forward = self.fasta_reader.get_reverse_complement(var_seq)
            else:
                var_seq_forward = var_seq

            ref_allele = current_base
            alt_allele = current_base + var_seq_forward
            vcf_pos = anchor_pos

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

        elif var_type == 'delins':
            raise ValueError(
                "VCF conversion is not supported for delins variants; "
                "split the variant into its deletion and insertion parts")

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
            "reference_cds": "",
            "reference_protein": "",
            "alternative_cds": "",
            "alternative_protein": "",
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

            # reference CDS sequence (including the stop codon)
            wt_cds_full = self.get_cds_sequence(found_id, include_utr=False)
            if verbose:
                print(f"  Transcript total length: {total_len} bp")
                print(f"  Reference CDS length: {len(wt_cds_full)} bp")
                if len(wt_cds_full) > 0:
                    print(f"  Reference CDS first 60bp: {wt_cds_full[:60]}")
                    print(f"  Reference CDS last 60bp: {wt_cds_full[-60:]}")

            # translate the reference sequence
            wt_protein, wt_cds_translated = self.translator.translate(wt_cds_full)
            if verbose:
                print(f"  Reference protein length: {len(wt_protein)} aa")
                if len(wt_protein) > 0:
                    print(f"  Reference protein first 30aa: {wt_protein[:30]}")
                    if len(wt_protein) > 30:
                        print(f"  Reference protein last 30aa: {wt_protein[-30:]}")
                    if wt_protein.endswith('*'):
                        print("  ✓ Reference protein ends with a stop codon")
                    else:
                        print("  ⚠ Reference protein does not end with a stop codon")

            # CDS+3'UTR sequence used for applying the variant
            mut_cds_with_utr = self.get_cds_sequence(found_id, include_utr=True)
            if verbose:
                print(f"  Alternative CDS+3'UTR length: {len(mut_cds_with_utr)} bp")

            mut_cds_full, _, _, _ = self.apply_variant_to_sequence(mut_cds_with_utr, hgvs)
            if verbose:
                print(f"  Alternative CDS+3'UTR length (after variant): {len(mut_cds_full)} bp")

            # translate the alternative sequence
            mut_protein, mut_cds_translated = self.translator.translate(mut_cds_full)
            if verbose:
                print(f"  Alternative protein length: {len(mut_protein)} aa")
                if len(mut_protein) > 0:
                    print(f"  Alternative protein first 30aa: {mut_protein[:30]}")
                    if len(mut_protein) > 30:
                        print(f"  Alternative protein last 30aa: {mut_protein[-30:]}")

            nmd_class = self.classify_nmd(found_id, wt_protein, mut_protein,
                                          wt_cds_full, mut_cds_full, hgvs)
            if verbose:
                print(f"  NMD class: {nmd_class}")

            # reference codon range affected by an ins/delins/del: from the
            # codon containing pos1 through the codon containing pos2.
            # For an insertion the right flank is the codon after pos1
            # (insertion between pos1 | pos1+1), and pos2 must be adjacent.
            _, vt, p1, p2, _ = self.parse_hgvs(hgvs)
            ref_codon_range = None
            var_is_ins = False
            if vt == 'ins':
                if p2 and p2 != p1 + 1:
                    raise ValueError(
                        f"Invalid insertion {hgvs}: c.{p1}_{p2}ins requires "
                        f"adjacent positions (c.{p1}_{p1 + 1}ins)")
                if p1 % 3 == 0:
                    # codon boundary: the plain ins naming with the two
                    # flanking reference codons applies
                    ref_codon_range = ((p1 + 2) // 3, ((p1 + 1) + 2) // 3)
                    var_is_ins = True
                else:
                    # insertion inside a codon: codon pos1 is split, so the
                    # protein-level change replaces that codon (delins); an
                    # ins at pos_pos would be invalid HGVS
                    codon = (p1 + 2) // 3
                    ref_codon_range = (codon, codon)
                    var_is_ins = False
            elif vt in ('delins', 'del', 'dup'):
                nt_last = p2 if p2 else p1
                ref_codon_range = ((p1 + 2) // 3, (nt_last + 2) // 3)
            # a variant that changes the translation initiation codon cannot
            # be predicted at the protein level (HGVS: p.Met1?); no protein
            # initiation means no NMD substrate. Judge by whether the variant
            # actually alters reference CDS nucleotides 1..3:
            # - a no-op change leaves the alternative CDS+3'UTR identical;
            # - del deletes start-codon bases (even a tandem ATG deletion
            #   removes the annotated start codon);
            # - delins/substitution must also change the first codon;
            # - ins/dup only matter when the insertion point splits the
            #   start codon (after nt 1 or 2) and changes the first codon.
            changed = mut_cds_full != mut_cds_with_utr
            wt_start = wt_cds_full[:3].upper()
            mut_start = mut_cds_full[:3].upper()
            if not changed:
                start_lost = False
            elif vt == '>':
                start_lost = p1 <= 3 and mut_start != wt_start
            elif vt == 'del':
                start_lost = p1 <= 3
            elif vt == 'delins':
                start_lost = p1 <= 3 and mut_start != wt_start
            elif vt == 'ins':
                start_lost = p1 <= 2 and mut_start != wt_start
            elif vt == 'dup':
                ins_point = p2 if p2 else p1
                start_lost = ins_point <= 2 and mut_start != wt_start
            else:
                start_lost = False
            if start_lost:
                first_aa = (self.translator.get_amino_acid_three_letter(wt_protein[0])
                            if wt_protein else 'Met')
                hgvsp = f"p.{first_aa}1?"
                nmd_class = 'Express'
            else:
                stop_relation, _, _, _ = self._stop_relation(
                    found_id, hgvs, wt_protein, mut_protein, wt_cds_full)
                stop_premature = (stop_relation == 'premature')
                hgvsp = self.get_protein_change(wt_protein, mut_protein,
                                                frameshift=self.is_frameshift_variant(hgvs),
                                                affected_end=self._affected_end(hgvs),
                                                cds_aa_len=len(wt_cds_full) // 3,
                                                stop_premature=stop_premature,
                                                ref_codon_range=ref_codon_range,
                                                var_is_ins=var_is_ins,
                                                var_is_dup=(vt == 'dup'))
            if verbose:
                print(f"  Protein change: {hgvsp}")

            try:
                vcf_result = self.get_vcf_info(hgvs, verbose)
            except Exception as e:
                if verbose:
                    print(f"  VCF conversion failed: {e}")
                else:
                    print(f"  Warning: vcf_info not available for {hgvs}: {e}")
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
                "reference_cds": wt_cds_translated,
                "reference_protein": wt_protein,
                "alternative_cds": mut_cds_translated,
                "alternative_protein": mut_protein,
                "nmder": nmd_class
            }
        except Exception as e:
            if verbose:
                print(f"  Error: {e}")
                import traceback
                traceback.print_exc()
            else:
                print(f"  Error: {hgvs}: {e}")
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
            "Output: --output DIR (default ./Result/nmdfs) -> one subfolder per "
            "query named after the query, each holding <query>.json; or "
            "--output FILE.json for a single query.\n\n"
            "Reference data auto-management:\n"
            "  Stored in the package's own data/ directory. At run time the\n"
            "  tool checks for the needed files and, if missing, asks whether\n"
            "  to download them from the official sources. --species selects\n"
            "  the species: human (default) uses RefSeq GRCh38 for NM_*/NR_*\n"
            "  and GENCODE v49 for everything else; mouse uses RefSeq GRCm39\n"
            "  and GENCODE vM36.\n"
            "  --download skips the question; --gtf/--fasta point at existing\n"
            "  files (both required); --data-dir changes the location. The\n"
            "  first conversion of a new GTF builds a parse cache\n"
            "  (--cache-dir, default: .cache next to the reference FASTA);\n"
            "  later runs load instantly.\n"
            "Dependency: python package pyfaidx (pip install pyfaidx)")
    )
    parser.add_argument("hgvs", nargs="*",
                        help="HGVS variant description(s), e.g. NM_033486.3:c.1521G>T")
    parser.add_argument("--input", "-i", metavar="FILE",
                        help="file with HGVS entries, one per line ('#' = comment); "
                             "may be combined with positional HGVS arguments")
    parser.add_argument("--output", default="./Result/nmdfs",
                        help="output directory (default ./Result/nmdfs): each query gets "
                             "a subfolder named after the query; or a .json file "
                             "path for a single query")
    parser.add_argument("--species", choices=("human", "mouse"), default="human",
                        help="reference species (default: human). Mouse uses "
                             "RefSeq GRCm39 for NM_*/NR_* transcripts and "
                             "GENCODE vM36 for everything else; transcript "
                             "IDs are species-specific (e.g. mouse Actb is "
                             "NM_007393.5)")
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

    if args.input and not os.path.exists(args.input):
        sys.exit(f"Error: input file not found: {args.input}")
    if bool(args.gtf) != bool(args.fasta):
        sys.exit("Error: --gtf and --fasta must be provided together")
    for opt, path in (('--gtf', args.gtf), ('--fasta', args.fasta)):
        if path and not os.path.exists(path):
            sys.exit(f"Error: file not found ({opt}): {path}")

    queries = _collect_queries(args.hgvs, args.input)
    if not queries:
        parser.error("provide at least one HGVS (positional or via --input FILE)")
    multi = len(queries) > 1
    if multi and args.output.lower().endswith('.json'):
        sys.exit("Error: --output FILE is only valid for a single HGVS; "
                 "pass an output directory (e.g. --output ./Result) for a list")

    data_dir = args.data_dir or _default_data_dir()
    refs = ensure_references(queries, data_dir, args.download,
                             args.gtf, args.fasta, species=args.species)

    logger, log_file = setup_logger('nmdfs')
    total_start = time.time()
    logger.info("=" * 60)
    logger.info("FULL PROCESS STARTED (SERtool)")
    logger.info(f"Input: {args.input if args.input else ', '.join(queries)}")
    logger.info(f"Tasks: {len(queries)} HGVS quer{'y' if len(queries) == 1 else 'ies'}")
    if args.gtf or args.fasta:
        ref_desc = f"custom ({args.species}, --gtf {args.gtf}, --fasta {args.fasta})"
    else:
        sets = REFERENCE_SETS[args.species]
        ref_desc = (f"RefSeq {sets['refseq']['assembly']} (NM_*/NR_*), "
                    f"GENCODE {sets['gencode']['label'].split()[1]} "
                    "(everything else)")
    logger.info(f"Species: {args.species}")
    logger.info(f"Reference: {ref_desc}")
    logger.info(f"Output Directory: {args.output}")
    logger.info("-" * 50)

    cprint(f"\nStarting {len(queries)} task(s)...", 'warn')

    species_note = ''
    if args.species != 'human':
        species_note = (f" in the {args.species} "
                        f"({REFERENCE_SETS[args.species]['refseq']['assembly']}) "
                        "annotation; use --species human for human transcripts")

    converters = {}
    results = []
    failures = 0
    total = len(queries)
    used_paths = set()
    for idx, hgvs in enumerate(queries, 1):
        key = 'custom' if (args.gtf or args.fasta) else _ref_key(hgvs)
        if key not in converters:
            gtf, fasta = refs[key]
            cache_dir = args.cache_dir or os.path.join(
                os.path.dirname(os.path.abspath(fasta)), '.cache')
            gtf_parser = GTFExonParser(gtf, cache_dir, args.force_reparse)
            fasta_reader = FastaReader(fasta)
            converters[key] = HGVSConverter(gtf_parser, fasta_reader,
                                            species_note=species_note)
        logger.info("\n" + "-" * 50)
        logger.info(f"Task: '{hgvs}'")
        started = time.time()
        result = converters[key].convert(hgvs, args.verbose)
        duration = time.time() - started
        out_path = _resolve_output(args.output, hgvs, multi)
        path_key = os.path.normcase(out_path)
        if path_key in used_paths:
            # two different queries can sanitize to the same file name
            # (e.g. ':' and '_'); disambiguate with a short hash
            tag = hashlib.md5(hgvs.encode('utf-8')).hexdigest()[:6]
            folder = os.path.dirname(out_path)
            root, ext = os.path.splitext(os.path.basename(out_path))
            parent = os.path.dirname(folder)
            new_folder = os.path.join(parent, os.path.basename(folder) + '_' + tag)
            out_path = os.path.join(new_folder, root + '_' + tag + ext)
            path_key = os.path.normcase(out_path)
        used_paths.add(path_key)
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
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
