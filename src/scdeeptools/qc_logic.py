"""QC metric computations for single-cell ATAC-seq.

All functions take a bgzip+tabix indexed fragments file (10x format: chrom, start, end, barcode, count)
and return per-barcode dictionaries.

ArchR-compatible definitions (2026-10-13):
- Counting unit: Tn5 insertions (both fragment ends, 2 per fragment).
- FRiP: insertions in merged peaks / total insertions.
- TSS enrichment: (insertions in TSS ±2000 bp window) / (insertions in two 100 bp flanks at [-2000, -1900) and [1900, 2000)).
  TSS from GTF `gene` records: TSS = `start` for `+`, `end` for `-` (1-based, converted to 0-based for overlap).
"""

from bisect import bisect_right
from collections import defaultdict

import pysam


def compute_fragment_stats(fragments_path: str) -> dict[str, dict]:
    """Compute fragment length statistics per barcode.

    Returns dict[barcode] -> {n_fragments, mean_fragment_length, median_fragment_length, nucleosome_ratio}
    where n_fragments counts fragment rows (not expanded by the count column).
    """
    lengths = defaultdict(list)
    tbx = pysam.TabixFile(fragments_path)
    for line in tbx.fetch():
        _chrom, start, end, barcode, _count = line.strip().split("\t", 4)
        lengths[barcode].append(int(end) - int(start))

    out = {}
    for bc, lens in lengths.items():
        if not lens:
            out[bc] = {"n_fragments": 0, "mean_fragment_length": 0.0,
                        "median_fragment_length": 0.0, "nucleosome_ratio": 0.0}
            continue
        n = len(lens)
        lens.sort()
        out[bc] = {
            "n_fragments": n,
            "mean_fragment_length": sum(lens) / n,
            "median_fragment_length": lens[n // 2] if n % 2 else (lens[n // 2 - 1] + lens[n // 2]) / 2,
            "nucleosome_ratio": sum(1 for l in lens if 127 <= l <= 167) / max(1, sum(1 for l in lens if l < 127)),
        }
    return out


def _read_peaks_bed(peaks_bed: str) -> dict[str, list[tuple[int, int]]]:
    """Read peaks BED and return merged intervals per chrom."""
    peaks = defaultdict(list)
    with open(peaks_bed) as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, start, end = line.strip().split("\t", 2)[:3]
            peaks[chrom].append((int(start), int(end)))

    # Sort and merge overlapping intervals per chrom
    for chrom in peaks:
        peaks[chrom].sort()
        merged = []
        for s, e in peaks[chrom]:
            if not merged or s > merged[-1][1]:
                merged.append([s, e])
            else:
                merged[-1][1] = max(merged[-1][1], e)
        peaks[chrom] = [(s, e) for s, e in merged]
    return peaks


def compute_frip(fragments_path: str, peaks_bed: str) -> dict[str, float]:
    """Compute FRiP (Fraction of Reads in Peaks) per barcode.

    ArchR-compatible: counts Tn5 insertions (both fragment ends).
    Peaks BED: chrom, start, end (0-based half-open). An insertion counts if
    its position falls in a merged peak. A single fragment can contribute up to 2.
    """
    peaks = _read_peaks_bed(peaks_bed)

    # Fast interval check using binary search
    def in_peak(chrom: str, pos: int) -> bool:
        if chrom not in peaks:
            return False
        intervals = peaks[chrom]
        i = bisect_right(intervals, (pos, float("inf"))) - 1
        return bool(i >= 0 and intervals[i][0] <= pos < intervals[i][1])

    total = defaultdict(int)
    in_peaks = defaultdict(int)

    tbx = pysam.TabixFile(fragments_path)
    for line in tbx.fetch():
        chrom, start, end, barcode, count = line.strip().split("\t", 4)
        start, end, cnt = int(start), int(end), int(count)
        # Two insertions per fragment at 0-based positions start and end-1
        total[barcode] += 2 * cnt
        if in_peak(chrom, start):
            in_peaks[barcode] += cnt
        if in_peak(chrom, end - 1):
            in_peaks[barcode] += cnt

    out = {}
    for bc in total:
        out[bc] = in_peaks[bc] / total[bc] if total[bc] > 0 else 0.0
    return out




def _read_tss_bed(tss_bed: str) -> dict[str, list[int]]:
    """Read TSS BED (chrom, pos, ...) -> chrom -> list of 0-based TSS positions.
    Accepts any number of columns; only first two are used.
    """
    tss_by_chrom = defaultdict(list)
    with open(tss_bed) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                chrom, pos = parts[0], parts[1]
                tss_by_chrom[chrom].append(int(pos))
    for chrom in tss_by_chrom:
        tss_by_chrom[chrom].sort()
    return tss_by_chrom


def _build_tss_intervals(tss_by_chrom: dict[str, list[int]], window: int = 2000, flank: int = 100) -> dict[str, list[tuple]]:


    """Build merged, non-overlapping TSS windows with flanking regions.

    ArchR-compatible:
    - TSS window: [tss - window, tss + window) (0-based half-open)
    - Left flank:  [tss - window, tss - window + flank) i.e., [-2000, -1900)
    - Right flank: [tss + window - flank, tss + window) i.e., [1900, 2000)
    All coordinates 0-based relative to TSS.

    Overlapping windows from nearby genes are merged to avoid double-counting.
    """
    intervals = defaultdict(list)
    for chrom, tss_list in tss_by_chrom.items():
        for tss in tss_list:
            w_start = max(0, tss - window)
            w_end = tss + window
            left_flank_start = max(0, tss - window)
            left_flank_end = max(0, tss - window + flank)
            right_flank_start = tss + window - flank
            right_flank_end = tss + window
            intervals[chrom].append((w_start, w_end, left_flank_start, left_flank_end, right_flank_start, right_flank_end))

    # Sort by window start
    for chrom in intervals:
        intervals[chrom].sort(key=lambda x: x[0])

    # Merge overlapping windows
    merged = defaultdict(list)
    for chrom, ivals in intervals.items():
        if not ivals:
            continue
        cur = list(ivals[0])
        for w_start, w_end, lf_start, lf_end, rf_start, rf_end in ivals[1:]:
            if w_start <= cur[1]:  # overlaps current window
                cur[1] = max(cur[1], w_end)
                cur[3] = max(cur[3], lf_end)
                cur[4] = min(cur[4], rf_start)
                cur[5] = max(cur[5], rf_end)
            else:
                merged[chrom].append(tuple(cur))
                cur = [w_start, w_end, lf_start, lf_end, rf_start, rf_end]
        merged[chrom].append(tuple(cur))
    return merged


def compute_tss_enrichment(fragments_path: str, tss_bed: str, window: int = 2000, flank: int = 100) -> dict[str, float]:
    """Compute TSS enrichment per barcode (ArchR-compatible).

    Counts Tn5 insertions (both fragment ends).
    TSS enrichment = (insertions in TSS window) / (insertions in left + right flanks).
    Window: ±2000 bp. Flanks: 100 bp at the edges of the window ([-2000,-1900) and [1900,2000)).
    """
    tss_by_chrom = _read_tss_bed(tss_bed)
    tss_intervals = _build_tss_intervals(tss_by_chrom, window, flank)

    def find_interval(chrom: str, pos: int) -> tuple[int, int, int, int] | None:
        """Return (w_start, w_end, lf_end, rf_start) for the interval containing pos, or None."""
        if chrom not in tss_intervals:
            return None
        ivals = tss_intervals[chrom]
        i = bisect_right(ivals, (pos, float("inf"), float("inf"), float("inf"), float("inf"), float("inf"))) - 1
        if i >= 0:
            w_start, w_end, _lf_start, lf_end, rf_start, _rf_end = ivals[i]
            if w_start <= pos < w_end:
                return (w_start, w_end, lf_end, rf_start)
        return None

    total_w = defaultdict(int)
    total_f = defaultdict(int)

    tbx = pysam.TabixFile(fragments_path)
    for line in tbx.fetch():
        chrom, start, end, barcode, count = line.strip().split("\t", 4)
        start, end, cnt = int(start), int(end), int(count)
        # Two insertions per fragment
        for pos in (start, end - 1):
            iv = find_interval(chrom, pos)
            if iv:
                w_start, w_end, lf_end, rf_start = iv
                total_w[barcode] += cnt
                # Check if in left flank [w_start, lf_end) or right flank [rf_start, w_end)
                if w_start <= pos < lf_end or rf_start <= pos < w_end:
                    total_f[barcode] += cnt

    out = {}
    all_barcodes = set(total_w) | set(total_f)
    for bc in all_barcodes:
        w = total_w.get(bc, 0)
        f = total_f.get(bc, 0)
        out[bc] = (w / f) if f > 0 else 0.0
    return out


def compute_all_qc(fragments_path: str, peaks_bed: str | None = None, tss_bed: str | None = None) -> dict[str, dict]:
    """Compute all QC metrics and combine into per-barcode dict."""
    stats = compute_fragment_stats(fragments_path)
    frip = compute_frip(fragments_path, peaks_bed) if peaks_bed else {}
    tss = compute_tss_enrichment(fragments_path, tss_bed) if tss_bed else {}

    all_barcodes = set(stats) | set(frip) | set(tss)
    out = {}
    for bc in all_barcodes:
        d = stats.get(bc, {"n_fragments": 0, "mean_fragment_length": 0.0,
                           "median_fragment_length": 0.0, "nucleosome_ratio": 0.0})
        if frip:
            d["FRiP"] = frip.get(bc, 0.0)
        if tss:
            d["TSS_enrichment"] = tss.get(bc, 0.0)
        out[bc] = d
    return out