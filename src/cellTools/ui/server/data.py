"""Plot data: the columns binary format and the readers of what the tools wrote.

Columns format (``application/x-cellstudio-columns``): ``u32`` little-endian header length, a UTF-8
JSON header (space-padded so the data starts on a 4-byte boundary of the body), then the data.
``offset`` of a column is in bytes from the start of the data and 4-byte aligned.
"""
from __future__ import annotations

import csv
import functools
import io
import json
import math
import struct
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

import numpy as np

MEDIA_TYPE = "application/x-cellstudio-columns"
DTYPES = ("float32", "uint16", "uint8")


class DataNotFound(LookupError):
    """The data is not there (the phase was not run, or the tool did not write it)."""


@dataclass
class Column:
    name: str
    values: np.ndarray
    categories: list[str] | None = None


def encode_columns(columns: list[Column]) -> bytes:
    n = len(columns[0].values) if columns else 0
    metas, blobs, offset = [], [], 0
    for c in columns:
        dtype = str(c.values.dtype)
        if dtype not in DTYPES:
            raise ValueError(f"column {c.name!r}: dtype {dtype} not in {DTYPES}")
        if len(c.values) != n:
            raise ValueError(f"column {c.name!r} has {len(c.values)} values, expected {n}")
        raw = np.ascontiguousarray(c.values).astype(c.values.dtype.newbyteorder("<"), copy=False).tobytes()
        meta: dict[str, Any] = dict(name=c.name, dtype=dtype, offset=offset)
        if c.categories is not None:
            meta["categories"] = c.categories
        metas.append(meta)
        pad = -len(raw) % 4
        blobs.append(raw + b"\0" * pad)
        offset += len(raw) + pad
    header = json.dumps(dict(n=n, columns=metas), separators=(",", ":")).encode()
    header += b" " * (-(4 + len(header)) % 4)
    return struct.pack("<I", len(header)) + header + b"".join(blobs)


def decode_columns(body: bytes) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    """Inverse of ``encode_columns``: (header, {name: array})."""
    (hlen,) = struct.unpack_from("<I", body, 0)
    header = json.loads(body[4:4 + hlen])
    base, n = 4 + hlen, header["n"]
    out = {c["name"]: np.frombuffer(body, dtype=np.dtype(c["dtype"]).newbyteorder("<"), count=n,
                                    offset=base + c["offset"]) for c in header["columns"]}
    return header, out


# ---- tables ------------------------------------------------------------------------------------
def _read_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    """Header and rows of a TSV; ``#`` comment lines are skipped."""
    if not path.is_file():
        raise DataNotFound(f"{path.name} not found; run the phase first")
    with open(path, newline="") as f:
        rows = [r for r in csv.reader(f, delimiter="\t") if r and not r[0].startswith("#")]
    if not rows:
        raise DataNotFound(f"{path.name} is empty")
    return rows[0], rows[1:]


def _num(s: str) -> float | None:
    try:
        v = float(s)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def _bool(s: str) -> bool:
    return s.strip().lower() in ("true", "1", "yes")


def _col(header: list[str], rows: list[list[str]], *names: str) -> list[str] | None:
    for n in names:
        if n in header:
            i = header.index(n)
            return [r[i] for r in rows]
    return None


def _f32(values: list[str]) -> np.ndarray:
    return np.array([float("nan") if (v := _num(x)) is None else v for x in values], dtype=np.float32)


def _qc_table(path: Path) -> tuple[list[str] | None, list[Column]]:
    """The barcodes (None when the table has no such column) and the per-cell columns of a cellQC-rna table."""
    header, rows = _read_tsv(path)
    total = _col(header, rows, "total_counts")
    genes = _col(header, rows, "n_genes", "n_genes_by_counts")
    mt = _col(header, rows, "pct_mt", "pct_counts_mt")
    passed = _col(header, rows, "pass_qc")
    if total is None or genes is None or mt is None or passed is None:
        raise DataNotFound(f"{path.name}: expected columns total_counts, n_genes, pct_mt, pass_qc")
    t, g = _f32(total), _f32(genes)
    comp = _col(header, rows, "complexity")
    if comp is not None:
        complexity = _f32(comp)
    else:  # log10(n_genes) / log10(total_counts), 0 when total_counts <= 1
        with np.errstate(divide="ignore", invalid="ignore"):
            complexity = np.where(t > 1, np.log10(np.maximum(g, 1)) / np.log10(np.maximum(t, 2)), 0)
        complexity = complexity.astype(np.float32)
    return _col(header, rows, "barcode"), [
        Column("total_counts", t), Column("n_genes", g), Column("pct_mt", _f32(mt)), Column("complexity", complexity),
        Column("pass_qc", np.array([_bool(x) for x in passed], dtype=np.uint8))]


def qc_cells(path: Path) -> list[Column]:
    return _qc_table(path)[1]


# What removes a cell on the QC screen. Codes are indices into REMOVED_BY: 0 passes, 1..7 the one gate that
# removes it, 8 more than one gate. Same rule as cellQC-rna and as the client (qcmath.js removedBy).
REMOVED_BY = ["pass", "min_genes", "max_genes", "min_counts", "max_counts", "min_complexity",
              "min_pct_mt", "max_pct_mt", "several"]
# gate -> (metric, passes?); max_pct_mt is strict; a NaN metric fails every gate that is on
_GATE_TESTS = {
    "min_genes": ("n_genes", np.greater_equal), "max_genes": ("n_genes", np.less_equal),
    "min_counts": ("total_counts", np.greater_equal), "max_counts": ("total_counts", np.less_equal),
    "min_complexity": ("complexity", np.greater_equal),
    "min_pct_mt": ("pct_mt", np.greater_equal), "max_pct_mt": ("pct_mt", np.less),
}


def removed_by(metrics: dict[str, np.ndarray], thresholds: dict[str, float | None]) -> np.ndarray:
    """uint8 code per cell for the applied ``thresholds`` (None = gate off)."""
    n = len(metrics["total_counts"])
    failed, code = np.zeros(n, dtype=np.uint8), np.zeros(n, dtype=np.uint8)
    for gate, (metric, passes) in _GATE_TESTS.items():
        t = thresholds.get(gate)
        if t is None:
            continue
        bad = ~passes(np.asarray(metrics[metric], dtype=np.float64), float(t))  # float64 like the client
        failed += bad
        code[bad] = REMOVED_BY.index(gate)
    code[failed > 1] = REMOVED_BY.index("several")
    return code


def scree(path: Path) -> list[dict[str, Any]]:
    header, rows = _read_tsv(path)
    out = []
    for r in rows:
        rec: dict[str, Any] = {}
        for k, v in zip(header, r):
            if k == "pc":
                rec["pc"] = int(v)
            elif k in ("is_elbow", "selected_jackstraw"):
                rec[k] = None if v == "NA" else _bool(v)
            else:
                rec[k] = _num(v)
        out.append(rec)
    return out


def doublet_scores(path: Path) -> list[Column]:
    header, rows = _read_tsv(path)
    score = _col(header, rows, "doublet_score")
    pred = _col(header, rows, "predicted_doublet")
    if score is None or pred is None:
        raise DataNotFound(f"{path.name}: expected columns doublet_score, predicted_doublet")
    return [Column("score", _f32(score)), Column("predicted", np.array([_bool(x) for x in pred], dtype=np.uint8))]


def doublet_hist(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise DataNotFound(f"{path.name} not found; run the phase first")
    threshold = None
    for line in path.read_text().splitlines():
        if line.startswith("# threshold="):
            threshold = _num(line.split("=", 1)[1])
    _, rows = _read_tsv(path)
    bins = [dict(lo=_num(r[0]), hi=_num(r[1]), observed=int(r[2]), simulated=int(r[3])) for r in rows]
    return dict(threshold=threshold, bins=bins)


def read_decisions(store: Path, tool: str) -> dict[str, Any] | None:
    """The tool's decisions.json beside ``store`` (``<stem>.<tool>.decisions.json``), None if absent."""
    p = sidecar_path(store, tool)
    if not p.is_file():
        return None
    try:
        data = json.loads(p.read_text())
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def sidecar_path(store: Path, tool: str) -> Path:
    name = store.name.removesuffix(".zarr").removesuffix(".tsv")
    return store.with_name(f"{name}.{tool}.decisions.json")


# ---- embedding ---------------------------------------------------------------------------------
def _category_codes(values: np.ndarray) -> tuple[np.ndarray, list[str]]:
    labels = [str(v) for v in values]
    uniq = sorted(set(labels), key=lambda s: (0, int(s)) if s.lstrip("-").isdigit() else (1, s))
    index = {u: i for i, u in enumerate(uniq)}
    return np.array([index[x] for x in labels], dtype=np.uint16), uniq


def embedding(store: Path, cluster_store: Path | None = None) -> list[Column]:
    """x, y from obsm/X_umap of ``store``, the per-cell QC metrics, and the cluster labels from
    ``cluster_store`` (a copy of the same graph store, so the same cells in the same order)."""
    if not store.is_dir():
        raise DataNotFound(f"{store.name} not found; run the umap phase first")
    try:
        import zarr
        g = zarr.open_group(str(store), mode="r")
    except ImportError as e:
        raise DataNotFound("reading the embedding needs the zarr package") from e
    except Exception as e:  # noqa: BLE001
        raise DataNotFound(f"{store.name} cannot be read: {e}") from e
    if "obsm" not in g or "X_umap" not in g["obsm"]:
        raise DataNotFound(f"no UMAP in {store.name} (obsm/X_umap): compute it first")
    xy = np.asarray(g["obsm"]["X_umap"][:], dtype=np.float32)
    cols = [Column("x", np.ascontiguousarray(xy[:, 0])), Column("y", np.ascontiguousarray(xy[:, 1]))]
    obs = g["obs"] if "obs" in g else {}
    labels = obs
    if cluster_store is not None and cluster_store.is_dir():
        try:
            labels = zarr.open_group(str(cluster_store), mode="r")["obs"]
        except Exception:  # noqa: BLE001
            labels = {}
    for key in ("leiden", "cluster"):
        if key in labels:
            codes, cats = _category_codes(np.asarray(labels[key][:]))
            if len(codes) == len(xy):
                cols.append(Column("cluster", codes, cats))
            break
    for name, keys in (("total_counts", ("total_counts",)), ("n_genes", ("n_genes", "n_genes_by_counts")),
                       ("pct_mt", ("pct_mt", "pct_counts_mt"))):
        for key in keys:
            if key in obs:
                cols.append(Column(name, np.asarray(obs[key][:], dtype=np.float32)))
                break
    if "pass_qc" in obs:
        cols.append(Column("pass_qc", np.asarray(obs["pass_qc"][:]).astype(np.uint8)))
    return cols


def qc_view(store: Path, qc_table: Path, thresholds: dict[str, float | None]) -> list[Column]:
    """All cells on a UMAP for the QC screen: x, y from ``store`` (laid out with every gate off), joined by
    barcode to the rows of the current QC table, which give the metrics; ``removed_by`` follows the current
    ``thresholds``, so changing a gate needs a new QC run but never a new layout."""
    if not store.is_dir():
        raise DataNotFound("no layout of all cells yet: press 'Show removed cells on a UMAP'")
    try:
        import zarr
        g = zarr.open_group(str(store), mode="r")
    except ImportError as e:
        raise DataNotFound("reading the layout needs the zarr package") from e
    except Exception as e:  # noqa: BLE001
        raise DataNotFound(f"{store.name} cannot be read: {e}") from e
    if "obsm" not in g or "X_umap" not in g["obsm"] or "obs" not in g:
        raise DataNotFound(f"no UMAP in {store.name} (obsm/X_umap): compute the layout again")
    xy = np.asarray(g["obsm"]["X_umap"][:], dtype=np.float32)
    obs = g["obs"]
    key = obs.attrs.get("_index", "_index")
    if key not in obs:
        raise DataNotFound(f"{store.name} has no barcodes (obs/{key})")
    layout_bc = [b.decode() if isinstance(b, bytes) else str(b) for b in np.asarray(obs[key][:])]
    table_bc, cols = _qc_table(qc_table)
    if table_bc is None:
        raise DataNotFound(f"{qc_table.name} has no barcode column; run qc again")
    row = {b: i for i, b in enumerate(table_bc)}
    pick = np.array([row.get(b, -1) for b in layout_bc], dtype=np.int64)
    if len(pick) != len(xy) or not (pick >= 0).any():
        raise DataNotFound("the layout and the QC table have no cells in common; compute the layout again")
    keep = pick >= 0  # the layout can hold fewer cells than the table (never more)
    metrics = {c.name: c.values[pick[keep]] for c in cols}
    return [Column("x", np.ascontiguousarray(xy[keep, 0])), Column("y", np.ascontiguousarray(xy[keep, 1])),
            Column("removed_by", removed_by(metrics, thresholds), list(REMOVED_BY)),
            *(Column(m, metrics[m]) for m in ("total_counts", "n_genes", "pct_mt", "complexity"))]


# ---- markers: the table cellMarkers wrote, and the cluster store for the groups and the dotplot ----------
MARKER_STR = ("contrast", "group_a", "group_b", "gene", "gene_id", "p_adj_method")
MARKER_INT = ("n_a", "n_b")
MARKER_FLOAT = ("pct_a", "pct_b", "mean_a", "mean_b", "log2fc", "z", "p", "p_adj")
MARKER_SORTS = ("gene", "n_a", "n_b", "pct_a", "pct_b", "mean_a", "mean_b", "log2fc", "z", "p", "p_adj")
MARKER_CAP = 300.0  # -log10(p_adj) shown for p_adj = 0


class BadQuery(ValueError):
    """A query value the markers endpoints do not accept; the message names the parameter (422)."""


@dataclass(frozen=True)
class MarkerTable:
    rows: tuple[dict[str, Any], ...]  # file order, typed
    contrasts: tuple[str, ...]  # labels in file order


def _sig(x: float | None) -> float | None:
    """Floats leave the API with at most seven significant digits."""
    return None if x is None else float(f"{x:.7g}")


def _marker_row(columns: list[str], cells: list[str]) -> dict[str, Any]:
    row: dict[str, Any] = {}
    for name, raw in zip(columns, cells):
        if name in MARKER_FLOAT:
            row[name] = _sig(_num(raw))
        elif name in MARKER_INT:
            row[name] = int(raw) if raw else None
        elif name == "tested":
            row[name] = raw.strip().lower() == "true"
        else:
            row[name] = raw or None
    return row


@functools.lru_cache(maxsize=8)
def _parse_markers(path: str, size: int, mtime_ns: int) -> MarkerTable:
    columns, cells = _read_tsv(Path(path))
    rows = tuple(_marker_row(columns, c) for c in cells)
    return MarkerTable(rows, tuple(dict.fromkeys(r["contrast"] for r in rows)))


def markers_table(path: Path) -> MarkerTable:
    """The parsed markers table, parsed once per (path, size, mtime)."""
    try:
        st = path.stat()
    except FileNotFoundError:
        raise DataNotFound("no markers table yet: run markers first") from None
    return _parse_markers(str(path), st.st_size, st.st_mtime_ns)


def _query_num(query: Mapping[str, str], name: str, default: Any, *, kind: type = float,
               lo: float | None = None, hi: float | None = None) -> Any:
    raw = query.get(name)
    if raw is None:
        return default
    try:
        value = kind(raw)
    except ValueError:
        raise BadQuery(f"{name}: not a {kind.__name__}: {raw!r}") from None
    if not math.isfinite(value) or (lo is not None and value < lo) or (hi is not None and value > hi):
        raise BadQuery(f"{name}: out of range: {raw!r}")
    return value


def _query_choice(query: Mapping[str, str], name: str, choices: tuple[str, ...], default: str | None) -> str | None:
    raw = query.get(name)
    if raw is None:
        return default
    if raw not in choices:
        raise BadQuery(f"{name}: must be one of {', '.join(choices)}")
    return raw


def contrast_names(table: MarkerTable, decisions: dict | None) -> list[str]:
    """Every contrast of the run: the labels in the table, then those the decisions counted without rows."""
    counted = (decisions or {}).get("counts", {}).get("genes_tested", {})
    return list(dict.fromkeys([*table.contrasts, *counted]))


def _resolve_contrast(query: Mapping[str, str], table: MarkerTable, decisions: dict | None) -> tuple[str | None, list[str]]:
    names = contrast_names(table, decisions)
    wanted = query.get("contrast")
    if wanted is None:
        return (names[0] if names else None), names
    if wanted not in names:
        raise DataNotFound(f"no contrast '{wanted}'; have: {', '.join(names)}")
    return wanted, names


def _rows_of(table: MarkerTable, contrast: str | None) -> list[dict[str, Any]]:
    return [r for r in table.rows if r["contrast"] == contrast] if contrast is not None else []


def markers_rows(table: MarkerTable, decisions: dict | None, query: Mapping[str, str]) -> dict[str, Any]:
    """One page of the table of a contrast, filtered and sorted."""
    contrast, names = _resolve_contrast(query, table, decisions)
    offset = _query_num(query, "offset", 0, kind=int, lo=0)
    limit = _query_num(query, "limit", 100, kind=int, lo=1, hi=1000)
    sort = _query_choice(query, "sort", MARKER_SORTS, None)
    order = _query_choice(query, "order", ("asc", "desc"), "asc")
    direction = _query_choice(query, "direction", ("up", "down", "both"), "both")
    tested = _query_choice(query, "tested", ("true", "false"), "false") == "true"
    text = query.get("q", "").lower()
    min_abs = _query_num(query, "min_abs_log2fc", 0.0, lo=0)
    max_p = _query_num(query, "max_p_adj", None, lo=0)
    min_pct = _query_num(query, "min_pct", None, lo=0)

    def keep(r: dict[str, Any]) -> bool:
        if text and text not in (r["gene"] or "").lower() and text not in (r["gene_id"] or "").lower():
            return False
        if tested and not r["tested"]:
            return False
        lfc = r["log2fc"]
        if direction == "up" and (lfc is None or lfc <= 0):
            return False
        if direction == "down" and (lfc is None or lfc >= 0):
            return False
        if min_abs > 0 and (lfc is None or abs(lfc) < min_abs):
            return False
        if max_p is not None and (r["p_adj"] is None or r["p_adj"] > max_p):
            return False
        if min_pct is not None:
            pcts = [p for p in (r["pct_a"], r["pct_b"]) if p is not None]
            if not pcts or max(pcts) < min_pct:
                return False
        return True

    rows = [r for r in _rows_of(table, contrast) if keep(r)]
    if sort is not None:  # missing values last, whichever the order
        present = [r for r in rows if r[sort] is not None]
        present.sort(key=lambda r: r[sort], reverse=order == "desc")
        rows = present + [r for r in rows if r[sort] is None]
    diag = (decisions or {}).get("diagnostics", {})
    return {"contrast": contrast, "contrasts": names, "p_adjust": diag.get("p_adjust"),
            "p_caveat": diag.get("p_caveat"), "total": len(rows), "offset": offset, "limit": limit,
            "rows": rows[offset:offset + limit]}


def _neglog10(r: dict[str, Any]) -> float | None:
    if not r["tested"]:
        return 0.0
    if r["p_adj"] is None:
        return None
    return MARKER_CAP if r["p_adj"] == 0 else _sig(min(MARKER_CAP, -math.log10(r["p_adj"])))


def markers_volcano(table: MarkerTable, decisions: dict | None, query: Mapping[str, str]) -> dict[str, Any]:
    """Parallel arrays over every row of a contrast (untested genes only when the run wrote them)."""
    contrast, _ = _resolve_contrast(query, table, decisions)
    rows = _rows_of(table, contrast)
    diag = (decisions or {}).get("diagnostics", {})
    return {"contrast": contrast, "p_adjust": diag.get("p_adjust"), "min_logfc": diag.get("min_logfc"),
            "n": len(rows), "gene": [r["gene"] for r in rows], "gene_id": [r["gene_id"] for r in rows],
            "log2fc": [r["log2fc"] for r in rows], "neglog10_p_adj": [_neglog10(r) for r in rows],
            "z": [r["z"] for r in rows], "tested": [r["tested"] for r in rows]}


def _open_zarr(store: Path) -> Any:
    try:
        import zarr
    except ImportError as e:
        raise DataNotFound("reading the store needs the zarr package") from e
    try:
        return zarr.open_group(str(store), mode="r")
    except Exception as e:  # noqa: BLE001 - an unreadable store is "not there" for the UI
        raise DataNotFound(f"{store.name} cannot be read: {e}") from e


def _cluster_codes(cluster_store: Path, groupby: str) -> tuple[np.ndarray, list[str]]:
    """Per-cell group codes and the group ids, in the store's category order."""
    if not cluster_store.is_dir():
        raise DataNotFound("no cluster store: run cluster first")
    obs = _open_zarr(cluster_store)["obs"]
    if groupby not in obs:
        raise DataNotFound(f"no column '{groupby}' in the cluster store")
    import zarr
    col = obs[groupby]
    if isinstance(col, zarr.Group):  # AnnData categorical: codes into categories, in the store's order
        cats = [str(c) for c in np.asarray(col["categories"][:])]
        return np.asarray(col["codes"][:]).astype(np.uint16), cats
    codes, cats = _category_codes(np.asarray(col[:]))
    return codes, cats


def cluster_groups(cluster_store: Path, groupby: str) -> dict[str, Any]:
    codes, cats = _cluster_codes(cluster_store, groupby)
    counts = np.bincount(codes, minlength=len(cats))
    return {"groupby": groupby, "n_cells": int(len(codes)),
            "groups": [{"id": c, "n": int(n)} for c, n in zip(cats, counts)]}


def _group_stats(store: Path, codes: np.ndarray, n_groups: int, cols: np.ndarray,
                 n_genes: int) -> tuple[np.ndarray, np.ndarray]:
    """Mean X and fraction of cells with X > 0, per group (rows) and picked gene (columns)."""
    import zarr

    X = _open_zarr(store)["X"]
    sizes = np.bincount(codes, minlength=n_groups).astype(np.float64)
    sums = np.zeros((n_groups, len(cols)))
    hits = np.zeros((n_groups, len(cols)))
    if isinstance(X, zarr.Group):  # CSR: only the stored entries of the picked genes are read
        data, indices, indptr = (np.asarray(X[k][:]) for k in ("data", "indices", "indptr"))
        lut = np.full(n_genes, -1, dtype=np.int64)
        lut[cols] = np.arange(len(cols))
        hit = np.flatnonzero(np.isin(indices, cols))
        cells = np.searchsorted(indptr, hit, side="right") - 1
        k, vals = lut[indices[hit]], data[hit].astype(np.float64)
        np.add.at(sums, (codes[cells], k), vals)
        np.add.at(hits, (codes[cells], k), (vals > 0).astype(np.float64))
    else:  # dense
        block = np.asarray(X.oindex[:, cols], dtype=np.float64)
        np.add.at(sums, codes, block)
        np.add.at(hits, codes, (block > 0).astype(np.float64))
    return sums / sizes[:, None], hits / sizes[:, None]


def dotplot_picks(table: MarkerTable, decisions: dict | None, query: Mapping[str, str]) -> list[dict[str, Any]]:
    """The genes of the dotplot: ``genes`` (gene ids, wins) or the top positive markers of each contrast."""
    if query.get("genes") is not None:
        ids = [g.strip() for g in query["genes"].split(",") if g.strip()]
        if not ids:
            raise BadQuery("genes: no gene_id given")
        return [{"gene": None, "gene_id": g, "contrast": None} for g in dict.fromkeys(ids)]
    top = _query_num(query, "top", 5, kind=int, lo=1, hi=20)
    picks: dict[str, dict[str, Any]] = {}
    for name in contrast_names(table, decisions):
        cand = sorted((r for r in _rows_of(table, name)
                       if r["tested"] and r["z"] is not None and r["log2fc"] is not None and r["log2fc"] > 0),
                      key=lambda r: r["z"], reverse=True)
        for r in cand[:top]:
            if r["gene_id"] not in picks:
                picks[r["gene_id"]] = {"gene": r["gene"], "gene_id": r["gene_id"], "contrast": name}
    return list(picks.values())


def markers_dotplot(cluster_store: Path, groupby: str, picks: list[dict[str, Any]],
                    p_adjust: str | None) -> dict[str, Any]:
    """Mean and fraction of X per group for the picked genes, every cell of the store."""
    if not cluster_store.is_dir():
        raise DataNotFound("no cluster store: run cluster first")
    var = _open_zarr(cluster_store)["var"]
    symbols = [str(s) for s in np.asarray(var[var.attrs.get("_index", "_index")][:]).tolist()]
    if "gene_ids" not in var:
        raise DataNotFound("the cluster store has no var/gene_ids column")
    ids = [str(s) for s in np.asarray(var["gene_ids"][:]).tolist()]
    pos = {g: i for i, g in enumerate(ids)}
    for p in picks:
        if p["gene_id"] not in pos:
            raise BadQuery(f"genes: unknown gene_id {p['gene_id']!r}")
        i = pos[p["gene_id"]]
        p["gene"] = str(symbols[i])
    codes, cats = _cluster_codes(cluster_store, groupby)
    cols = np.array([pos[p["gene_id"]] for p in picks], dtype=np.int64)
    mean, pct = _group_stats(cluster_store, codes, len(cats), cols, len(ids))
    return {"groupby": groupby, "groups": cats, "p_adjust": p_adjust, "genes": picks,
            "mean": [[_sig(float(x)) for x in row] for row in mean.T],
            "pct": [[_sig(float(x)) for x in row] for row in pct.T]}


def markers_text(path: Path, delimiter: str, contrast: str | None) -> str | Path:
    """The file as written (``path``), or its header and the rows of one contrast in the same order."""
    if contrast is None:
        return path
    quoting = csv.QUOTE_NONE if delimiter == "\t" else csv.QUOTE_MINIMAL
    out = io.StringIO()
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter=delimiter, quoting=quoting)
        writer = csv.writer(out, delimiter=delimiter, quoting=quoting, lineterminator="\n")
        writer.writerow(next(reader))
        writer.writerows(r for r in reader if r and r[0] == contrast)
    return out.getvalue()
