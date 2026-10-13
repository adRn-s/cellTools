"""QC metric computations for single-cell ATAC-seq.

All functions take a bgzip+tabix indexed fragments file (10x format: chrom, start, end, barcode, count)
and return per-barcode dictionaries.

FRiP and TSS enrichment follow SnapATAC2 v2.10.0 (`snapatac2-core/src/preprocessing/qc.rs`):
- Counting unit: Tn5 insertions (0-based `start` and `end - 1`); the `count` column is ignored.
- FRiP: insertions in merged peaks / total insertions.
- TSS enrichment: per-base profile over TSS +-2000, strand-mirrored; 11 bp mean at the TSS / (mean of outer 100 bp each side + 0.1).
  TSS = GTF `transcript` start-1 (`+`) or end-1 (`-`).
"""

from bisect import bisect_left, bisect_right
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
    """Compute FRiP per barcode, following SnapATAC2 (`snap.metrics.frip`, `count_as_insertion=True`).

    Each fragment gives two insertions at 0-based `start` and `end - 1`; the `count` column is ignored.
    Peaks BED: chrom, start, end (0-based half-open), merged first so overlapping peaks count an insertion once.
    """
    peaks = _read_peaks_bed(peaks_bed)

    def in_peak(chrom: str, pos: int) -> bool:
        intervals = peaks.get(chrom)
        if not intervals:
            return False
        i = bisect_right(intervals, (pos, float("inf"))) - 1
        return bool(i >= 0 and intervals[i][0] <= pos < intervals[i][1])

    total = defaultdict(int)
    in_peaks = defaultdict(int)

    tbx = pysam.TabixFile(fragments_path)
    for line in tbx.fetch():
        chrom, start, end, barcode, _count = line.rstrip("\n").split("\t", 4)
        total[barcode] += 2
        in_peaks[barcode] += in_peak(chrom, int(start)) + in_peak(chrom, int(end) - 1)

    return {bc: in_peaks[bc] / n for bc, n in total.items()}




def _read_tss_bed(tss_bed: str) -> dict[str, tuple[list[int], list[bool]]]:
    """Read TSS BED -> chrom -> (sorted 0-based TSS positions, parallel is_forward flags).

    Columns: chrom, 0-based TSS position, optional strand (`+`/`-`; default `+`). Further columns are ignored.
    Identical (chrom, position, strand) entries collapse to one (GENCODE lists many transcripts per TSS; SnapATAC2
    counts such a TSS once -- verified against `snap.metrics.tsse`).
    """
    by_chrom = defaultdict(list)
    with open(tss_bed) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                fwd = not (len(parts) > 2 and parts[2] == "-")
                by_chrom[parts[0]].append((int(parts[1]), fwd))
    out = {}
    for chrom, v in by_chrom.items():
        v = sorted(set(v))
        out[chrom] = ([p for p, _ in v], [s for _, s in v])
    return out


def compute_tss_enrichment(
    fragments_path: str, tss_bed: str, window: int = 2000, flank: int = 100, half_smooth: int = 5
) -> dict[str, float]:
    """Compute TSS enrichment per barcode, following SnapATAC2 (`snap.metrics.tsse`).

    Each fragment gives two insertions (0-based `start` and `end - 1`); the `count` column is ignored.
    A promoter spans [max(0, tss - window), tss + window]. Each insertion adds 1 to the profile of every
    promoter containing it, at offset `pos - promoter_start` (`+`) or `tss + window - pos` (`-`).
    TSSe = mean of the (2*half_smooth + 1) bases around the TSS / (mean of the outer `flank` bases on each side + 0.1).
    """
    tss = _read_tss_bed(tss_bed)
    centre = defaultdict(int)
    edge = defaultdict(int)
    barcodes = set()

    tbx = pysam.TabixFile(fragments_path)
    for line in tbx.fetch():
        chrom, start, end, barcode, _count = line.rstrip("\n").split("\t", 4)
        barcodes.add(barcode)
        entry = tss.get(chrom)
        if entry is None:
            continue
        positions, fwd = entry
        for pos in (int(start), int(end) - 1):
            for i in range(bisect_left(positions, pos - window), bisect_right(positions, pos + window)):
                t = positions[i]
                off = pos - max(0, t - window) if fwd[i] else t + window - pos
                if abs(off - window) <= half_smooth:
                    centre[barcode] += 1
                if off < flank or off >= 2 * window + 1 - flank:
                    edge[barcode] += 1

    n = 2 * half_smooth + 1
    return {bc: (centre[bc] / n) / (edge[bc] / (2 * flank) + 0.1) for bc in barcodes}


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