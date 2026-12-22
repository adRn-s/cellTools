"""Marker scoring for one-vs-rest differential expression results (Seurat-style weighting).

    Score = minmax( (minmax(-log10 padj) * 3 + minmax(|log2FC|) * 7) * pct.1 * (1 - pct.2) )

Each term is min-max scaled over all genes. Constant input scales to 0 (R's version gives NaN).
"""
import numpy as np


def minmax(x):
    x = np.asarray(x, dtype=float)
    lo, hi = np.nanmin(x), np.nanmax(x)
    return np.zeros_like(x) if hi == lo else (x - lo) / (hi - lo)


def marker_score(padj, log2fc, pct1, pct2):
    """Score each gene; padj is clamped at 1e-300 so -log10 stays finite."""
    raw = (minmax(-np.log10(np.maximum(padj, 1e-300))) * 3 + minmax(np.abs(log2fc)) * 7) * pct1 * (1 - pct2)
    return minmax(raw)
