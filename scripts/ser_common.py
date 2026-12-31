"""Shared library for the SERtool command line.

Detection of Sequence-Enriched Regions (SER) in proteins and nucleic acids.

This module holds the common machinery of the tool: colored console output,
logging setup, FASTA loading, the linear threshold model (formula, fix,
score and proportion modes), exact sub-window scoring of merged regions,
the max-window (HMS)
scan strategy and Excel export. scripts/scan.py is the command-line front-end
built on top of it.
"""

import logging
import math
import os
import re
import sys
import time
from collections import defaultdict
from datetime import datetime
from typing import Any, Callable, Dict, Iterable, List, NamedTuple, Optional, Tuple, Union

from Bio import SeqIO
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from tqdm import tqdm

# ---------------------------------------------------------------------------
# Console output
# ---------------------------------------------------------------------------

COLORS = {
    'success': '\033[38;5;28m',   # green
    'warn': '\033[38;5;220m',     # yellow
    'dim': '\033[38;5;245m',      # gray
    'error': '\033[38;5;196m',    # red
    'orange': '\033[38;5;208m',   # orange
    'white': '\033[38;5;231m',    # white
    'end': '\033[0m',
}


def cprint(text: str, color: str = '') -> None:
    """Print text to the terminal, wrapped in the given color."""
    print(f"{COLORS.get(color, '')}{text}{COLORS['end']}")


# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------

class ConsoleFormatter(logging.Formatter):
    """Colorize log records by level without mutating them."""

    LEVEL_COLORS = {
        logging.INFO: COLORS['success'],
        logging.WARNING: COLORS['warn'],
        logging.ERROR: COLORS['error'],
    }

    def format(self, record: logging.LogRecord) -> str:
        message = record.getMessage()
        if not message.startswith(('\033[', COLORS['end'])):
            color = self.LEVEL_COLORS.get(record.levelno, '')
            message = f"{color}{message}{COLORS['end']}"
        return message


def setup_logger(task_name: str, log_dir: str = "./logs") -> Tuple[logging.Logger, str]:
    """Create a logger writing to both a timestamped file and the console."""
    os.makedirs(log_dir, exist_ok=True)
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    safe_name = re.sub(r'[\\/:*?"<>|]', '_', task_name)
    log_filename = os.path.join(log_dir, f"log_{safe_name}_{timestamp}.txt")

    logger = logging.getLogger(task_name)
    logger.setLevel(logging.INFO)
    logger.propagate = False
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
        handler.close()

    fh = logging.FileHandler(log_filename, encoding='utf-8')
    fh.setFormatter(logging.Formatter('[%(asctime)s] %(message)s', datefmt='%H:%M:%S'))
    logger.addHandler(fh)

    ch = logging.StreamHandler(sys.stdout)
    ch.setFormatter(ConsoleFormatter())
    logger.addHandler(ch)

    return logger, log_filename


# ---------------------------------------------------------------------------
# Input / threshold model
# ---------------------------------------------------------------------------

_PATTERN_WORD_RE = re.compile(r'^[A-Za-z.]+$')


def validate_pattern_words(words: Iterable[str], task_text: str = '') -> None:
    """Reject pattern symbols other than ASCII letters and '.' wildcards."""
    for word in words:
        if not _PATTERN_WORD_RE.fullmatch(word):
            bad = ''.join(sorted({
                ch for ch in word
                if not (('A' <= ch <= 'Z') or ('a' <= ch <= 'z') or ch == '.')
            }))[:12]
            label = f" in pattern {task_text!r}" if task_text else ''
            raise ValueError(
                f"Invalid pattern character(s) {bad!r}{label}: pattern words may "
                "contain only ASCII letters and '.' wildcards (use '-' to "
                "separate equivalent words)")


def validate_sequence_alphabet(seq: str, record_name: str = '') -> None:
    """Reject sequence symbols other than ASCII letters.

    Wildcard '.' matches exactly one residue character, so sequences may not
    contain gaps, stop symbols, digits, whitespace or punctuation.
    """
    if not seq:
        return
    if not (seq.isascii() and seq.isalpha()):
        bad = ''.join(sorted({
            ch for ch in seq
            if not (('A' <= ch <= 'Z') or ('a' <= ch <= 'z'))
        }))[:12]
        label = f" in record {record_name!r}" if record_name else ''
        raise ValueError(
            f"Invalid sequence character(s) {bad!r}{label}: sequences may "
            "contain only ASCII letters A-Z/a-z (no gaps, '*', digits, "
            "whitespace inside the sequence, or punctuation)")


def load_sequences(filepath: str, logger: logging.Logger) -> Dict[str, str]:
    """Load all records of a FASTA file into {description: sequence}.

    Records sharing the same description overwrite each other (the last
    one wins); a warning is logged so silent data loss stays visible.
    """
    logger.info(f"Loading sequences from {filepath}...")
    start = time.time()
    try:
        records = list(SeqIO.parse(filepath, "fasta"))
    except Exception as e:
        logger.error(f"Failed to read FASTA file: {e}")
        raise
    sequences: Dict[str, str] = {}
    duplicates = 0
    for record in records:
        if record.description in sequences:
            duplicates += 1
        # normalize case: soft-masked (lowercase) FASTA input must match the
        # uppercase patterns the same way
        seq = str(record.seq).upper()
        validate_sequence_alphabet(seq, record.description)
        sequences[record.description] = seq
    if duplicates:
        logger.warning(f"{duplicates} duplicate FASTA descriptions were "
                        "overwritten (last record kept)")
    logger.info(f"Loaded {len(sequences)} sequences in {time.time() - start:.2f}s")
    return sequences


def calculate_k_b(hit1: int, window1: int,
                   hit2: Optional[int] = None, window2: Optional[int] = None) -> Tuple[float, float]:
    """Fit the linear threshold model  window = k * hit + b  from calibration points.

    One point (hit1, window1) defines a proportional model through the origin;
    two points define the full line.
    """
    if hit1 <= 0:
        raise ValueError("Hit1 must be > 0")
    if window1 <= 0:
        raise ValueError("Window1 must be > 0")
    if (hit2 is None) != (window2 is None):
        raise ValueError("hit2 and window2 must be provided together")
    if hit2 is not None:
        if hit2 <= 0 or hit2 == hit1:
            raise ValueError("Invalid second point")
        if window2 is None or window2 <= 0:
            raise ValueError("Window2 must be > 0")
        if window2 == window1:
            raise ValueError("Window sizes of the two points must differ")
        k = (window2 - window1) / (hit2 - hit1)
        if k <= 0:
            raise ValueError("Calibration points must give a positive slope: "
                             "the window must grow with the hit")
        b = window1 - k * hit1
    else:
        k = window1 / hit1
        b = 0.0
    return k, b


def window_to_hit(window_size: int, k: float, b: float) -> int:
    """Reverse the model window = k * hit + b:  hit = ceil((window - b) / k).

    The threshold is the smallest whole hit count that satisfies the model
    (rounded up), clamped to at least 1. The ratio is rounded to 9 decimals
    first so calibration points map back to exactly their given hit.
    """
    return max(1, math.ceil(round((window_size - b) / k, 9)))


def parse_points(mode: str, raw_points: Optional[List[int]]) -> List[int]:
    """Validate --point values; fall back to defaults in 'formula' mode."""
    if mode in ('score', 'proportion'):
        if raw_points is not None:
            raise ValueError("--point is not used in 'score'/'proportion' mode; "
                             "these modes set the model parameters directly "
                             "via --score/--ratio")
        return []
    if mode == 'formula':
        if raw_points is None:
            return [18, 20, 30, 50]
        if len(raw_points) not in (2, 4):
            raise ValueError("In 'formula' mode, --point must have 2 or 4 integers")
        return raw_points
    if raw_points is None or len(raw_points) % 2 != 0:
        raise ValueError("In 'fix' mode, --point must provide an even number of integers")
    for i in range(0, len(raw_points), 2):
        if raw_points[i] <= 0 or raw_points[i + 1] <= 0:
            raise ValueError("In 'fix' mode, --point hit and window values must be > 0")
    return raw_points


# ---------------------------------------------------------------------------
# Pattern matching helpers
# ---------------------------------------------------------------------------

def matches_pattern(pattern: str, text: str) -> bool:
    """True if text matches pattern, where '.' in the pattern is a wildcard."""
    return len(pattern) == len(text) and all(p == '.' or p == t
                                            for p, t in zip(pattern, text))


def is_start_match(sequence: str, patterns: List[str]) -> bool:
    """True if the sequence starts with any pattern ('.' matches any residue)."""
    return any(matches_pattern(p, sequence[:len(p)]) for p in patterns)


def is_end_match(sequence: str, patterns: List[str]) -> bool:
    """True if the sequence ends with any pattern ('.' matches any residue)."""
    return any(matches_pattern(p, sequence[-len(p):]) for p in patterns)


# ---------------------------------------------------------------------------
# Hit bookkeeping and Excel export
# ---------------------------------------------------------------------------

# Excel silently refuses cell text longer than this, so long listings are
# summarized instead of being cut without notice.
_EXCEL_CELL_LIMIT = 32_767


def _clip_cell(text: str) -> Tuple[str, bool]:
    """Clip text to Excel's per-cell limit, appending an explicit marker.

    Returns (text, was_clipped).
    """
    if len(text) <= _EXCEL_CELL_LIMIT:
        return text, False
    marker = "…[truncated]"
    return text[:_EXCEL_CELL_LIMIT - len(marker)] + marker, True


class Region(NamedTuple):
    """A maximal contiguous stretch built from overlapping or touching intervals."""

    start: int                 # 1-based inclusive
    end: int                   # 1-based inclusive
    sequence: str


def _merge_intervals(items: List[Any]) -> List[Region]:
    """Join intervals that overlap or touch into maximal contiguous regions.

    `items` expose start, end (1-based, inclusive) and sequence. A region
    starts with the first interval's sequence and grows by the parts later
    intervals add on its right.
    """
    regions: List[Region] = []
    for item in sorted(items, key=lambda x: (x.start, x.end)):
        if regions and item.start <= regions[-1].end + 1:
            last = regions[-1]
            extra = (item.sequence[last.end - item.start + 1:]
                     if item.end > last.end else '')
            regions[-1] = Region(last.start, max(last.end, item.end),
                                 last.sequence + extra)
        else:
            regions.append(Region(item.start, item.end, item.sequence))
    return regions


def _format_regions(regions: List[Region]) -> Tuple[str, int]:
    """Format regions as 'start-end:sequence' entries, separated by '; '.

    When the full listing would exceed Excel's cell limit, list as many
    regions as fit and summarize the remainder. Returns (text, omitted).
    """
    ordered = sorted(regions, key=lambda x: x.start)
    full = "; ".join(f"{r.start}-{r.end}:{r.sequence}" for r in ordered)
    if len(full) <= _EXCEL_CELL_LIMIT:
        return full, 0

    entries = []
    used = 0
    omitted = len(ordered)
    for r in ordered:
        entry = f"{r.start}-{r.end}:{r.sequence}"
        cost = len(entry) + (2 if entries else 0)
        if used + cost > _EXCEL_CELL_LIMIT - 40:
            break
        entries.append(entry)
        used += cost
        omitted -= 1
    text = "; ".join(entries)
    if omitted:
        marker = f"… (+{omitted} more regions not shown)"
        text = marker if not text else text + "; " + marker
    return text, omitted


class Hit(NamedTuple):
    """A window reaching the hit threshold (coordinates are 0-based)."""

    gene_name: str
    window_start: int       # 0-based start position
    window_end: int         # 0-based exclusive end (start + window_size)
    window_sequence: str
    window_size: int
    hit_count: int


class MatchedWindow(NamedTuple):
    """A recorded window with 1-based inclusive coordinates."""

    start: int
    end: int
    sequence: str
    size: int
    hit_count: int


def _best_scoring_subwindow(window: Union[MatchedWindow, Region],
                            patterns: List[str], pattern_length: int) -> List[Dict[str, Any]]:
    """Exact best-scoring subwindow of a matched window or merged region.

    Every contiguous subwindow is scored with 2 * L * H - len, where H counts
    the matches (overlaps included) fully contained in it. Both branches run
    in time linear in the length of the region, so merged regions of any size
    are searched exactly: single-residue patterns without wildcards with
    Kadane's algorithm, other patterns with per-residue match counts and
    prefix sums (subwindows shorter than the longest word are enumerated
    directly). Ties are broken by longer length, then earlier start.
    """
    seq = window.sequence
    W = len(seq)
    has_dots = any('.' in p for p in patterns)

    if not has_dots and all(len(p) == 1 for p in patterns):
        # Single-residue patterns without wildcards: a hit residue is worth
        # +1 and every other residue -1, so the best subwindow is the run
        # with the maximum sum.
        hit_chars = set(patterns)
        best_score = None
        best_i = best_j = 0
        cur = 0
        cur_start = 0
        for idx, ch in enumerate(seq):
            wgt = 1 if ch in hit_chars else -1
            if cur + wgt < wgt:
                cur = wgt
                cur_start = idx
            else:
                cur += wgt
            cur_len = idx - cur_start + 1
            best_len = best_j - best_i + 1
            if (best_score is None or cur > best_score or
                    (cur == best_score and
                     (cur_len > best_len or
                      (cur_len == best_len and cur_start < best_i)))):
                best_score = cur
                best_i = cur_start
                best_j = idx
        i, j, score = best_i, best_j, best_score
    else:
        # Other patterns. A match adds its gain when its last residue is
        # reached and every residue costs 1, so the score of a subwindow is
        # a prefix-sum difference minus the matches that start before the
        # subwindow and are therefore not contained in it.
        word_max = max(len(p) for p in patterns)
        gain = 2 * pattern_length
        cost = 1
        ends = [0] * W                  # matches ending at each residue
        words = []                      # (word length, prefix sums of match
                                        #  starts, match ends) per word
        for word in patterns:
            Lw = len(word)
            pref = [0] * (W + 1)
            here = [0] * W
            for t in range(W - Lw + 1):
                if matches_pattern(word, seq[t:t + Lw]):
                    here[t + Lw - 1] = 1
                    ends[t + Lw - 1] += 1
                    pref[t + 1] = pref[t] + 1
                else:
                    pref[t + 1] = pref[t]
            for t in range(max(0, W - Lw + 1), W):
                pref[t + 1] = pref[t]
            words.append((Lw, pref, here))

        balance = [0] * (W + 1)         # balance[t]: score mass of residues < t
        for t in range(W):
            balance[t + 1] = balance[t] + gain * ends[t] - cost
        # For every first usable residue k: the largest balance at or after
        # k, and the last residue holding it (the longest subwindow).
        suffix_max = [0] * W
        suffix_last = [0] * W
        suffix_max[W - 1] = balance[W]
        suffix_last[W - 1] = W - 1
        for k in range(W - 2, -1, -1):
            if balance[k + 1] > suffix_max[k + 1]:
                suffix_max[k] = balance[k + 1]
                suffix_last[k] = k
            else:
                suffix_max[k] = suffix_max[k + 1]
                suffix_last[k] = suffix_last[k + 1]

        best = None                     # (score, length, -start), largest wins
        for i in range(W):
            # subwindows shorter than the longest word
            hits = 0
            for j in range(i, min(W, i + word_max - 1)):
                for Lw, pref, _here in words:
                    s = j - Lw + 1
                    if s >= i:
                        hits += pref[s + 1] - pref[s]
                cand = (gain * hits - cost * (j - i + 1), j - i + 1, -i)
                if best is None or cand > best:
                    best = cand
            # subwindows at least as long as the longest word
            k = i + word_max - 1
            if k < W:
                outside = 0             # matches starting before i
                for Lw, _pref, here in words:
                    for e in range(i, min(i + Lw - 1, W)):
                        outside += here[e]
                cand = (suffix_max[k] - balance[i] - gain * outside,
                        suffix_last[k] - i + 1, -i)
                if best is None or cand > best:
                    best = cand
        score, length, neg_start = best
        i = -neg_start
        j = i + length - 1

    sub = seq[i:j + 1]
    start = window.start + i
    end = window.start + j
    info_str = f"[{start}-{end}] {score:+d}: {sub}"
    return [{
        'score': score,
        'info': info_str,
        'start': start,
        'end': end,
        'sequence': sub,
    }]


def save_to_excel(unique_sequences: Dict[str, Any], excel_file: str,
                  pattern_length: int, all_words: List[str],
                  logger: Optional[logging.Logger] = None,
                  configs: Optional[List[Tuple[int, int]]] = None) -> None:
    """Write one row per gene: matched regions, best-scoring sub-windows, score.

    configs: the (window, hit) threshold pairs that were scanned. When given,
    the Configurations column lists the pairs that produced matches; without
    it, the observed (hit, window) pairs of the matched windows are listed.
    """
    wb = Workbook()
    ws = wb.active
    ws.title = "Unique Sequences"

    headers = [
        'Item titles',
        'Sequence',
        'Matched Windows',
        'Configurations',
        'Max Diff Info',
        'Score',
    ]
    ws.append(headers)

    all_rows = []
    summarized_genes = 0
    clipped_cells = 0
    for gene, data in unique_sequences.items():
        matched_windows = data['Matched Windows']
        if not matched_windows:
            continue

        # Matched windows that overlap or touch form one region. Every
        # region is searched as a whole for its best sub-window, which covers
        # the windows of all (window, hit) configurations; the highest score
        # among the regions wins.
        regions = _merge_intervals(matched_windows)
        best = []
        for region in regions:
            best.extend(_best_scoring_subwindow(region, all_words,
                                                pattern_length))
        final_score = max(c['score'] for c in best)
        top = [c for c in best if c['score'] == final_score]
        top.sort(key=lambda c: c['start'])
        max_diff_info = "; ".join(c['info'] for c in top)

        window_str, omitted_windows = _format_regions(regions)
        if omitted_windows:
            summarized_genes += 1

        # (hit, window) pairs, hit first: the calibration convention is
        # hit = x, window = y. With the scanned threshold pairs, a pair is
        # listed when it produced at least one match; a window may match
        # with more hits than its threshold, so the observed pairs are
        # collapsed onto their configuration.
        if configs is not None:
            by_size: Dict[int, int] = {}
            for mw in matched_windows:
                by_size[mw.size] = max(by_size.get(mw.size, 0), mw.hit_count)
            pairs = sorted((h, w) for w, h in configs
                           if by_size.get(w, 0) >= h)
        else:
            pairs = sorted({(w.hit_count, w.size) for w in matched_windows})
        config_str = ", ".join(f"(H{h},W{w})" for h, w in pairs)

        all_rows.append([
            gene,
            data['Sequence'],
            window_str,
            config_str,
            max_diff_info,
            final_score,
        ])

    all_rows.sort(key=lambda x: (-x[5], x[0]))
    for row in all_rows:
        clipped_row = []
        for value in row:
            if isinstance(value, str):
                value, clipped = _clip_cell(value)
                clipped_cells += clipped
            clipped_row.append(value)
        ws.append(clipped_row)

    _style_report_sheet(ws, len(all_rows))

    wb.save(excel_file)
    if logger is not None and (summarized_genes or clipped_cells):
        logger.warning(
            f"Excel cell limit reached: Matched Windows summarized for "
            f"{summarized_genes} gene(s), {clipped_cells} cell(s) clipped. "
            f"The Configurations column still lists every configuration that matched.")
    cprint(f"✅ Excel saved: {excel_file}", 'success')


# ---------------------------------------------------------------------------
# Excel report styling
# ---------------------------------------------------------------------------

# Column widths (characters), in header order A..F
_COLUMN_WIDTHS = [36, 30, 70, 44, 56, 9]

_HEADER_FILL = PatternFill('solid', fgColor='2F6F8F')
_HEADER_FONT = Font(bold=True, color='FFFFFF', size=11)
_HEADER_ALIGN = Alignment(horizontal='left', vertical='center')
# Skip per-cell styling above this row count (huge reports); widths/freeze/filter still apply
_STYLE_ROW_LIMIT = 5000


def _style_report_sheet(ws, n_data_rows: int) -> None:
    """Header styling, column widths, frozen first row, auto-filter, top-aligned data."""
    headers = [c.value for c in ws[1]]
    for j, width in enumerate(_COLUMN_WIDTHS[:len(headers)], start=1):
        ws.column_dimensions[get_column_letter(j)].width = width

    for cell in ws[1]:
        cell.fill = _HEADER_FILL
        cell.font = _HEADER_FONT
        cell.alignment = _HEADER_ALIGN
    ws.row_dimensions[1].height = 22

    ws.freeze_panes = 'A2'
    ws.auto_filter.ref = ws.dimensions

    if n_data_rows <= _STYLE_ROW_LIMIT:
        left = Alignment(horizontal='left', vertical='top')
        for row in ws.iter_rows(min_row=2):
            for cell in row:
                cell.alignment = left


# ---------------------------------------------------------------------------
# Task driver
# ---------------------------------------------------------------------------

ScanFunction = Callable[[List[str], int, int], Iterable[Hit]]
# scan(words, window_size, min_hit) -> hits


def _log_hms_coverage(logger: logging.Logger, configs: List[Tuple[int, int]],
                      max_window_per_hit: Dict[int, int], mode: str,
                      start_window: int, end_window: int, window_step: int,
                      k: Optional[float], b: Optional[float]) -> None:
    """Log which window sizes each surviving (window, hit) config covers."""
    items = []
    for h in sorted(max_window_per_hit):
        max_w = max_window_per_hit[h]
        if mode == 'formula':
            covered_ws = [w for w in range(start_window, end_window + 1, window_step)
                          if window_to_hit(w, k, b) == h]
        else:
            covered_ws = [w for w, hit in configs if hit == h]
        covered_str = ",".join(f"W{w}" for w in sorted(covered_ws))
        items.append(f"W{max_w}:H{h:<2} ({covered_str})")
    logger.info("Max-Window Coverage Strategy (HMS):")
    for i in range(0, len(items), 4):
        logger.info("   " + "  ".join(items[i:i + 4]))


def run_task(sequences: Dict[str, str],
             task_words: str,
             start_window: int,
             end_window: int,
             window_step: int,
             mode: str,
             points: List[int],
             output_dir: str,
             input_filename: str,
             scan: ScanFunction,
             logger: logging.Logger,
             log_file: str,
             mode_value: Optional[float] = None,
             scan_factory: Optional[Callable[[Dict[str, str]], ScanFunction]] = None) -> Dict[str, Any]:
    """Scan all sequences for one pattern task and export the Excel report.

    `scan` is the engine-specific scanner: scan(words, window_size, min_hit)
    must yield Hit records. `mode_value` carries the --score threshold (score
    mode) or --ratio ratio (proportion mode); it is unused otherwise.
    `scan_factory` builds a scanner for a subset of sequences; when HMS keeps
    fewer configurations than generated, matched sequences are re-scanned
    with every configuration so the final report is complete.
    """
    # de-duplicate while keeping order: 'A-A' yields a single A word, so
    # the hit count and the scoring pattern set stay consistent
    raw_words = [w.strip() for w in task_words.split('-') if w.strip()]
    words = list(dict.fromkeys(raw_words))
    if not words:
        raise ValueError("No valid words in task")
    validate_pattern_words(words, task_words)
    pattern_length = len(words[0])
    if len({len(w) for w in words}) > 1:
        raise ValueError(
            f"All words in a task must have the same length: {task_words}")

    input_base = os.path.splitext(os.path.basename(input_filename))[0]
    excel_file = os.path.join(output_dir, f"{input_base}_{task_words}.xlsx")

    points_str = ",".join(map(str, points)) if points else "n/a"
    if mode == 'fix':
        window_str = "Window: from --point pairs (fix mode)"
    else:
        window_str = f"Window: {start_window}-{end_window} (wstep={window_step})"
    logger.info(f"Task: '{task_words}' | {window_str} | Mode: {mode} | "
                f"Points: {points_str}")

    # Build the (window, min_hits) configurations from the threshold model.
    configs: List[Tuple[int, int]] = []
    k: Optional[float] = None
    b: Optional[float] = None
    if mode == 'formula':
        h1, w1 = points[0], points[1]
        if len(points) == 4:
            k, b = calculate_k_b(h1, w1, points[2], points[3])
        else:
            k, b = calculate_k_b(h1, w1)
        configs = [(w, window_to_hit(w, k, b))
                   for w in range(start_window, end_window + 1, window_step)]
        logger.info(f"Formula mode: k={k:.6f}, b={b:.6f}")
    elif mode == 'fix':
        configs = [(points[i + 1], points[i]) for i in range(0, len(points), 2)]
    elif mode == 'score':
        # Special form of the linear model tied to the Score column:
        # window = 2*L*hit - score_threshold. This is the smallest window
        # threshold satisfying 2*L*H - W >= score_threshold, so a higher
        # score is stricter and a lower (or negative) score is more permissive.
        if mode_value is None:
            raise ValueError("--score threshold is required in score mode")
        score_threshold = float(mode_value)
        if not math.isfinite(score_threshold):
            raise ValueError("--score threshold must be a finite number")
        k = 2.0 * pattern_length
        b = -score_threshold
        configs = [(w, window_to_hit(w, k, b))
                   for w in range(start_window, end_window + 1, window_step)]
        logger.info(f"Score mode: window = {k:g}*hit {b:+g} "
                    f"(score threshold {score_threshold:g}, higher is stricter; "
                    f"pattern length {pattern_length})")
    elif mode == 'proportion':
        # Proportional special form through the origin, given as the share of
        # the window that must be matches: hit >= ratio * window. ratio = 1 is
        # full occupancy (hit = window). The threshold is rounded up, so a
        # window qualifies only at whole-hit counts that satisfy the share.
        if mode_value is None or not 0 < mode_value <= 1:
            raise ValueError("--ratio must be > 0 and <= 1")
        configs = [(w, max(1, math.ceil(round(mode_value * w, 9))))
                   for w in range(start_window, end_window + 1, window_step)]
        logger.info(f"Proportion mode: hit >= {mode_value:g} * window "
                    "(thresholds rounded up)")
    else:
        raise ValueError(f"Unknown mode: {mode}")
    logger.info(f"Generated {len(configs)} configurations")

    if mode == 'fix':
        final_configs = sorted(set(configs), key=lambda x: (x[0], x[1]))
        logger.info(f"Scanning {len(final_configs)} configs "
                    "(fix mode; all pairs scanned)")
    else:
        # Max-window coverage strategy: for each hit threshold keep only the
        # largest window requiring it, then sort by window size.
        max_window_per_hit: Dict[int, int] = defaultdict(int)
        for w, h in configs:
            if w > max_window_per_hit[h]:
                max_window_per_hit[h] = w

        final_configs = [(max_window_per_hit[h], h)
                         for h in sorted(max_window_per_hit)]
        final_configs.sort(key=lambda x: x[0])

        _log_hms_coverage(logger, configs, max_window_per_hit, mode,
                          start_window, end_window, window_step, k, b)
        logger.info(f"Scanning {len(final_configs)} configs (was {len(configs)})")

    all_configs = sorted(set(configs), key=lambda x: (x[0], x[1]))

    def collect_hits(scanner: ScanFunction, cfg_list: List[Tuple[int, int]],
                     result_map: Dict[str, Any], desc: str) -> None:
        for w, h in tqdm(cfg_list,
                         desc=desc,
                         unit="config",
                         ncols=100,
                         colour='green',
                         leave=True,
                         file=sys.stdout):
            for hit in scanner(words, w, h):
                gene_name = hit.gene_name
                entry = result_map.setdefault(
                    gene_name, {'Sequence': sequences[gene_name],
                                'Matched Windows': []})
                entry['Matched Windows'].append(MatchedWindow(
                    start=hit.window_start + 1,
                    end=hit.window_end,
                    sequence=hit.window_sequence,
                    size=hit.window_size,
                    hit_count=hit.hit_count))

    unique_sequences: Dict[str, Any] = {}
    task_start = time.time()
    start_time_str = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    logger.info(f"[{start_time_str}] Starting task: {task_words}")
    collect_hits(scan, final_configs, unique_sequences,
                 f"Scanning '{task_words}'")

    report_configs = final_configs
    if (len(final_configs) < len(all_configs) and unique_sequences
            and scan_factory is not None):
        candidate_sequences = {name: sequences[name]
                               for name in unique_sequences
                               if name in sequences}
        if candidate_sequences:
            logger.info(
                f"HMS matched {len(candidate_sequences)} sequence(s); "
                f"re-scanning them with all {len(all_configs)} configurations "
                f"for the final results ...")
            rescan_start = time.time()
            rescan = scan_factory(candidate_sequences)
            rescanned: Dict[str, Any] = {}
            collect_hits(rescan, all_configs, rescanned,
                         f"Re-scanning '{task_words}'")
            unique_sequences = rescanned
            report_configs = all_configs
            logger.info("Full-configuration re-scan finished in %.2fs"
                        % (time.time() - rescan_start))

    task_time = time.time() - task_start
    end_time_str = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    genes_found = len(unique_sequences)

    save_to_excel(unique_sequences, excel_file, pattern_length=pattern_length,
                  all_words=words, logger=logger, configs=report_configs)

    logger.info(f"[{end_time_str}] Task '{task_words}' completed!")
    logger.info(f"Found {genes_found} unique genes")
    logger.info(f"Duration: {task_time:.2f}s")
    logger.info(f"Excel saved to: {excel_file}")

    return {
        'task': task_words,
        'time': task_time,
        'genes_found': genes_found,
        'excel': excel_file,
        'start_time': start_time_str,
        'end_time': end_time_str,
        'log_file': log_file,
    }
