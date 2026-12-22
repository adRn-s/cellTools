"""Compact summaries of the plot data, so an agent reasons about thresholds without 100k-row arrays.

Pure functions of what the cellStudio data endpoints return (columns as numpy arrays, JSON rows).
``qc_summary`` mirrors the QC screen (``static/js/lib/qcmath.js``): same gates, same comparisons,
same MAD bound as ``cellQC-rna --min-genes auto``.
"""
from __future__ import annotations

import json
import struct
from typing import Any

import numpy as np

QUANTILES = (0.0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1.0)
QUANTILE_NAMES = ("min", "q01", "q05", "q25", "median", "q75", "q95", "q99", "max")

# Every QC gate: the field, the metric column it tests, and the comparison (as in qcmath.js).
GATES = (
    ("min_counts", "total_counts", "min"), ("max_counts", "total_counts", "max"),
    ("min_genes", "n_genes", "min"), ("max_genes", "n_genes", "max"),
    ("min_pct_mt", "pct_mt", "min"), ("max_pct_mt", "pct_mt", "max_strict"),
    ("min_complexity", "complexity", "min"),
)
METRICS = ("total_counts", "n_genes", "pct_mt", "complexity")


def decode_columns(body: bytes) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    """The ``application/x-cellstudio-columns`` body (``cellTools.ui.server.data``): (header, {name: array})."""
    (hlen,) = struct.unpack_from("<I", body, 0)
    header = json.loads(body[4:4 + hlen])
    base, n = 4 + hlen, header["n"]
    return header, {c["name"]: np.frombuffer(body, dtype=np.dtype(c["dtype"]).newbyteorder("<"), count=n,
                                             offset=base + c["offset"]) for c in header["columns"]}


def _r(v: Any, digits: int = 4) -> Any:
    """A number rounded to ``digits`` significant digits (JSON friendly; None for NaN)."""
    v = float(v)
    if not np.isfinite(v):
        return None
    return float(f"{v:.{digits}g}")


def quantiles(a: np.ndarray) -> dict[str, Any]:
    a = np.asarray(a, dtype=np.float64)
    a = a[np.isfinite(a)]
    if not a.size:
        return {}
    return {k: _r(v) for k, v in zip(QUANTILE_NAMES, np.quantile(a, QUANTILES))}


def mad_bound(values: np.ndarray, upper: bool, k: float = 3.0) -> float | None:
    """What ``auto`` picks for a min/max gate on a count: median -/+ k x 1.4826 x MAD on log1p, over all cells."""
    lg = np.log1p(np.asarray(values, dtype=np.float64))
    lg = lg[np.isfinite(lg)]
    if not lg.size:
        return None
    med = float(np.median(lg))
    mad = float(np.median(np.abs(lg - med)))
    t = med if mad == 0 else med + (1 if upper else -1) * k * 1.4826 * mad
    return max(0.0, float(np.expm1(t)))


def mad_suggestions(cols: dict[str, np.ndarray]) -> dict[str, Any]:
    return {"min_counts": _r(mad_bound(cols["total_counts"], False)), "max_counts": _r(mad_bound(cols["total_counts"], True)),
            "min_genes": _r(mad_bound(cols["n_genes"], False)), "max_genes": _r(mad_bound(cols["n_genes"], True))}


def qc_summary(cols: dict[str, np.ndarray], qc: dict[str, Any], resolved: dict[str, Any] | None = None,
               data_is_current: bool | None = None) -> dict[str, Any]:
    """Quantiles per metric, kept/removed under the CURRENT gates, and the MAD suggestions.

    ``qc``: the qc parameters of the workflow; ``resolved``: what the last QC run resolved its ``auto``
    gates to. A gate set to ``auto`` that the last run did not resolve is estimated with the MAD bound.
    ``cols`` come from the last QC run: a changed ``mt_prefix`` shows only after a re-run."""
    resolved = resolved or {}
    n = len(cols["total_counts"])
    suggested = mad_suggestions(cols)
    ok = np.ones(n, dtype=bool)
    gates: dict[str, Any] = {}
    off = []
    for field, col, op in GATES:
        v = qc.get(field)
        source = "set"
        if v == "auto":
            if isinstance(resolved.get(field), (int, float)):
                v, source = resolved[field], "auto, resolved by the last QC run"
            else:
                v, source = suggested.get(field), "auto, MAD estimate (not run with this setting yet)"
        if not isinstance(v, (int, float)) or isinstance(v, bool):
            off.append(field)
            continue
        a = cols[col]
        with np.errstate(invalid="ignore"):
            passed = a >= v if op == "min" else (a < v if op == "max_strict" else a <= v)
        gates[field] = dict(value=_r(v), source=source, cells_failing=int((~passed).sum()))
        ok &= passed
    kept = int(ok.sum())
    pct = np.asarray(cols["pct_mt"], dtype=np.float64)
    pct = pct[np.isfinite(pct)]
    median_mt = float(np.median(pct)) if pct.size else float("nan")
    out: dict[str, Any] = dict(
        cells=n, kept=kept, removed=n - kept, kept_fraction=_r(kept / n) if n else None,
        kept_in_last_qc_run=int(np.asarray(cols["pass_qc"]).sum()),
        data_is_current=data_is_current,
        gates=gates, gates_off=off,
        metrics={m: quantiles(cols[m]) for m in METRICS},
        mad_suggestions=suggested,
        mito=dict(median=_r(median_mt), q95=_r(np.quantile(pct, 0.95)) if pct.size else None,
                  q99=_r(np.quantile(pct, 0.99)) if pct.size else None, nuclei_like=bool(median_mt < 0.1)),
        notes=["cells_failing counts every cell failing that gate; a cell can fail several, so they do not add up to removed",
               "mad_suggestions are what `auto` would pick; the benchmarks did not show they beat the defaults"])
    return out


def scree_summary(rows: list[dict[str, Any]], resolved: dict[str, Any] | None = None,
                  use_pcs: Any = None) -> dict[str, Any]:
    """Variance explained, the elbow and the PCs needed for a share of the variance."""
    cum = [r.get("cum_variance_ratio") for r in rows]
    reach = {}
    for share in (0.5, 0.7, 0.8, 0.9):
        pc = next((r["pc"] for r, c in zip(rows, cum) if c is not None and c >= share), None)
        reach[f"{int(share * 100)}%"] = pc
    elbow = next((r["pc"] for r in rows if r.get("is_elbow")), None)
    jack = [r["pc"] for r in rows if r.get("selected_jackstraw")]
    resolved = resolved or {}
    return dict(
        n_pcs=len(rows), use_pcs=use_pcs, elbow_pc=elbow,
        pcs_to_reach_cumulative_variance=reach,
        variance_ratio_first_10=[_r(r.get("variance_ratio")) for r in rows[:10]],
        cum_variance_ratio_last=_r(cum[-1]) if cum and cum[-1] is not None else None,
        jackstraw=dict(computed=bool(jack) or any(r.get("jackstraw_p") is not None for r in rows),
                       selected_pcs=jack),
        resolved_by_last_run=resolved,
        notes=["use_pcs is a Features parameter: how many of the computed PCs the graph uses (None = all)",
               "the auto-* rules for use_pcs are opt-in: the benchmarks did not show they beat the default"])


def sweep_summary(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """The criterion rows of the resolution sweep, one per resolution (stability is not a recommendation)."""
    return [{k: (_r(v) if isinstance(v, float) else v) for k, v in r.items()} for r in rows]


def umap_summary(header: dict[str, Any], cols: dict[str, np.ndarray]) -> dict[str, Any]:
    """Cluster sizes (largest first) with their median position and QC metrics, and the extent of the layout."""
    n = int(header["n"])
    out: dict[str, Any] = dict(cells=n, x=quantiles(cols["x"]), y=quantiles(cols["y"]))
    if "cluster" not in cols:
        out["clusters"] = None
        out["note"] = "no cluster labels in the embedding: run the cluster phase"
        return out
    cats = next(c.get("categories") for c in header["columns"] if c["name"] == "cluster")
    codes = cols["cluster"]
    rows = []
    for code in np.unique(codes):
        m = codes == code
        row: dict[str, Any] = dict(cluster=cats[int(code)] if cats else int(code), cells=int(m.sum()),
                                   fraction=_r(m.sum() / n),
                                   center=[_r(np.median(cols["x"][m])), _r(np.median(cols["y"][m]))])
        for k in ("total_counts", "n_genes", "pct_mt"):
            if k in cols:
                row[f"median_{k}"] = _r(np.median(cols[k][m]))
        rows.append(row)
    rows.sort(key=lambda r: -r["cells"])
    out["n_clusters"] = len(rows)
    out["clusters"] = rows
    return out


def doublet_summary(header: dict[str, Any], cols: dict[str, np.ndarray], hist: dict[str, Any] | None) -> dict[str, Any]:
    flagged = int(np.asarray(cols["predicted"]).sum())
    return dict(cells=int(header["n"]), flagged=flagged, flagged_fraction=_r(flagged / max(1, int(header["n"]))),
                score=quantiles(cols["score"]), threshold=(hist or {}).get("threshold"))


def markers_summary(per_contrast: list[dict[str, Any]], test: Any, p_adjust: str | None, p_caveat: str | None,
                    warnings: list[str], thresholds: dict[str, Any]) -> dict[str, Any]:
    """One entry per contrast (tested genes, significant up and down, the top genes of each direction),
    plus the test, the p adjustment and the warnings the tool wrote."""
    return dict(test=(test.get("name") if isinstance(test, dict) else test), p_adjust=p_adjust, p_caveat=p_caveat,
                thresholds=thresholds, warnings=warnings, contrasts=per_contrast)
