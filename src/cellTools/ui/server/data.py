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


def atac_qc_cells(path: Path) -> list[Column]:
    """Per-cell columns of a cellQC-atac table: n_fragments, nucleosome_ratio, FRiP and TSS_enrichment (the ones the
    table has; FRiP and TSS need peaks and a gene annotation) and pass_qc."""
    header, rows = _read_tsv(path)
    passed = _col(header, rows, "pass_qc")
    if passed is None or _col(header, rows, "n_fragments") is None:
        raise DataNotFound(f"{path.name}: expected columns n_fragments, pass_qc")
    cols = [Column(name, _f32(values)) for name in ("n_fragments", "nucleosome_ratio", "FRiP", "TSS_enrichment")
            if (values := _col(header, rows, name)) is not None]
    cols.append(Column("pass_qc", np.array([_bool(x) for x in passed], dtype=np.uint8)))
    return cols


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
    for key in ("leiden", "wnn_leiden", "cluster"):  # wnn_leiden: the multiome WNN clusters
        if key in labels:
            codes, cats = _obs_codes(labels[key])
            if len(codes) == len(xy):
                cols.append(Column("cluster", codes, cats))
            break
    for name, keys in (("total_counts", ("total_counts",)), ("n_genes", ("n_genes", "n_genes_by_counts")),
                       ("pct_mt", ("pct_mt", "pct_counts_mt")), ("n_fragments", ("n_fragments",)),
                       ("nucleosome_ratio", ("nucleosome_ratio",)), ("FRiP", ("FRiP",)),
                       ("TSS_enrichment", ("TSS_enrichment",))):
        for key in keys:
            if key in obs:
                cols.append(Column(name, np.asarray(obs[key][:], dtype=np.float32)))
                break
    if "pass_qc" in obs:
        cols.append(Column("pass_qc", np.asarray(obs["pass_qc"][:]).astype(np.uint8)))
    keep = np.isfinite(xy).all(axis=1)
    if not keep.all():  # cells with no layout (ATAC: failed the peak filter) are not drawn
        cols = [Column(c.name, c.values[keep], c.categories) for c in cols]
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
MARKER_STR = ("contrast", "group_a", "group_b", "gene", "gene_id", "p_adj_method", "within")
MARKER_INT = ("n_a", "n_b")
MARKER_FLOAT = ("pct_a", "pct_b", "mean_a", "mean_b", "log2fc", "z", "p", "p_adj", "score")
MARKER_SORTS = ("gene", "n_a", "n_b", "pct_a", "pct_b", "mean_a", "mean_b", "log2fc", "z", "p", "p_adj", "score")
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
        present = [r for r in rows if r.get(sort) is not None]
        present.sort(key=lambda r: r[sort], reverse=order == "desc")
        rows = present + [r for r in rows if r.get(sort) is None]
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


def _obs_codes(col) -> tuple[np.ndarray, list[str]]:
    """Per-cell codes and category ids of an obs column: an AnnData categorical (a zarr group of codes and
    categories, -1 is NA and maps to the code after the last group) or a plain array of labels."""
    import zarr
    if isinstance(col, zarr.Group):
        cats = [str(c) for c in np.asarray(col["categories"][:])]
        codes = np.asarray(col["codes"][:]).astype(np.int64)
        return np.where(codes < 0, len(cats), codes).astype(np.uint16), cats
    return _category_codes(np.asarray(col[:]))


def _cluster_codes(cluster_store: Path, groupby: str) -> tuple[np.ndarray, list[str]]:
    """Per-cell group codes and the group ids, in the store's category order."""
    if not cluster_store.is_dir():
        raise DataNotFound("no cluster store: run cluster first")
    obs = _open_zarr(cluster_store)["obs"]
    if groupby not in obs:
        raise DataNotFound(f"no column '{groupby}' in the cluster store")
    return _obs_codes(obs[groupby])


META_MAX_DISTINCT = 100  # a groupby or within column with more distinct values cannot be used (contract 9, rule 5)


class MetadataError(ValueError):
    """A metadata file the markers phase cannot use; the message names the rule and the offending values."""


@dataclass(frozen=True)
class Metadata:
    """A metadata TSV: rows by barcode, and each column's values in row order (``""`` is NA)."""

    path: str
    barcodes: tuple[str, ...]
    index: dict[str, int]
    values: dict[str, tuple[str, ...]]
    na: dict[str, int]
    distinct: dict[str, int]


@functools.lru_cache(maxsize=4)
def _parse_metadata(path: str, size: int, mtime_ns: int) -> Metadata:
    try:
        with open(path, newline="", encoding="utf-8") as f:
            rows = csv.reader(f, delimiter="\t")
            header = next(rows, None)
            if header is None:
                raise MetadataError(f"{path}: the file is empty; the first line is the header")
            names = header[1:]
            seen: set[str] = set()
            for i, name in enumerate(names, start=2):
                if not name:
                    raise MetadataError(f"{path}: header column {i} has an empty name")
                if name in seen:
                    raise MetadataError(f"{path}: header column {name!r} is listed twice")
                seen.add(name)
            barcodes: list[str] = []
            index: dict[str, int] = {}
            cols: list[list[str]] = [[] for _ in names]
            for lineno, row in enumerate(rows, start=2):
                if not row:
                    continue
                if len(row) != len(header):
                    raise MetadataError(f"{path}: line {lineno} has {len(row)} fields, the header has {len(header)}")
                if not row[0]:
                    raise MetadataError(f"{path}: line {lineno} has an empty barcode")
                if row[0] in index:
                    raise MetadataError(f"{path}: barcode {row[0]!r} is listed twice (line {lineno})")
                index[row[0]] = len(barcodes)
                barcodes.append(row[0])
                for col, value in zip(cols, row[1:]):
                    col.append(value)
    except UnicodeDecodeError as e:
        raise MetadataError(f"{path}: not UTF-8 text") from e
    except csv.Error as e:
        raise MetadataError(f"{path}: {e}") from e
    except OSError as e:
        raise MetadataError(f"{path}: cannot be read ({e.strerror})") from e
    values = {name: tuple(col) for name, col in zip(names, cols)}
    return Metadata(path, tuple(barcodes), index, values,
                    {n: sum(1 for v in c if not v) for n, c in values.items()},
                    {n: len({v for v in c if v}) for n, c in values.items()})


def read_metadata(path: str | Path) -> Metadata:
    """The parsed metadata file at ``path`` (cached per size and mtime); MetadataError when unusable."""
    p = Path(path)
    try:
        st = p.stat()
    except OSError as e:
        raise MetadataError(f"metadata file {p} not found or unreadable") from e
    return _parse_metadata(str(p), st.st_size, st.st_mtime_ns)


def _obs(store: Path) -> Any:
    if not store.is_dir():
        raise DataNotFound("no cluster store: run cluster first")
    return _open_zarr(store)["obs"]


def store_barcodes(store: Path) -> list[str]:
    obs = _obs(store)
    return [str(s) for s in np.asarray(obs[obs.attrs.get("_index", "_index")][:]).tolist()]


def store_columns(store: Path) -> list[str]:
    obs = _obs(store)
    index = obs.attrs.get("_index", "_index")
    return [k for k in obs.keys() if k != index and not k.startswith("_")]


def check_clash(store: Path, meta: Metadata) -> None:
    """Rule 4: a metadata column named like an obs column of the store is an error."""
    obs_cols = set(store_columns(store))
    clash = [c for c in meta.values if c in obs_cols]
    if clash:
        raise MetadataError(f"metadata column {clash[0]!r} is also a column of the cluster store: rename it")


def check_coverage(store: Path, meta: Metadata) -> None:
    """Rule 1: every cell of the store has a row in the metadata file."""
    missing = [b for b in store_barcodes(store) if b not in meta.index]
    if missing:
        raise MetadataError(f"{len(missing)} cell(s) of the cluster store are missing from the metadata file "
                            f"(first 5: {', '.join(missing[:5])})")


def metadata_codes(store: Path, meta: Metadata, column: str) -> tuple[np.ndarray, list[str]]:
    """Group code per store cell for a metadata column; NA cells get the code after the last group."""
    barcodes = store_barcodes(store)
    check_coverage(store, meta)
    values = meta.values[column]
    labels = np.array([values[meta.index[b]] for b in barcodes], dtype=object)
    na = labels == ""
    present, cats = _category_codes(labels[~na])
    codes = np.full(len(labels), len(cats), dtype=np.uint16)
    codes[~na] = present
    return codes, cats


def group_codes(store: Path, groupby: str, meta: Metadata | None) -> tuple[np.ndarray, list[str]]:
    """Group code per store cell of ``groupby``: a metadata column when it is one, else a store column."""
    if meta is not None and groupby in meta.values:
        return metadata_codes(store, meta, groupby)
    return _cluster_codes(store, groupby)


def _reason(distinct: int) -> str | None:
    return f"{distinct} distinct values (more than {META_MAX_DISTINCT})" if distinct > META_MAX_DISTINCT else None


def column_entries(store: Path, meta: Metadata | None) -> list[dict[str, Any]]:
    """The columns the groups route offers: ``leiden`` first, then the metadata columns in file order."""
    _, cats = _cluster_codes(store, "leiden")
    entries = [{"name": "leiden", "source": "store", "n_distinct": len(cats), "na": 0,
                "usable": len(cats) <= META_MAX_DISTINCT, "reason": _reason(len(cats))}]
    if meta is not None:
        for name in meta.values:
            n = meta.distinct[name]
            entries.append({"name": name, "source": "metadata", "n_distinct": n, "na": meta.na[name],
                            "usable": n <= META_MAX_DISTINCT, "reason": _reason(n)})
    return entries


def markers_groups(store: Path, groupby: str, meta: Metadata | None) -> dict[str, Any]:
    """``GET /markers/groups``: the groups of ``groupby`` with their cell counts, and what the metadata adds."""
    columns = column_entries(store, meta)
    if groupby not in {c["name"] for c in columns} and groupby not in store_columns(store):
        raise BadQuery(f"groupby: no column {groupby!r} in the cluster store or the metadata")
    codes, cats = group_codes(store, groupby, meta)
    if len(cats) > META_MAX_DISTINCT:
        raise BadQuery(f"groupby {groupby!r} has {len(cats)} distinct values (more than {META_MAX_DISTINCT}): "
                       "it cannot be used")
    counts = np.bincount(codes, minlength=len(cats) + 1)
    warnings: list[str] = []
    na = int(counts[len(cats)])
    if na:
        warnings.append(f"{groupby}: {na} cell(s) with no value (NA) are left out of the groups")
    metadata = None
    if meta is not None:
        extra = len(meta.barcodes) - len(set(store_barcodes(store)))
        if extra:
            warnings.append(f"{extra} row(s) of the metadata file are not cells of the store (ignored)")
        metadata = {"path": meta.path, "rows": len(meta.barcodes), "extra_rows": extra,
                    "missing_cells": 0}  # a missing cell is a 422 above, so this is always 0 in a reply
    return {"groupby": groupby, "n_cells": int(len(codes)),
            "groups": [{"id": c, "n": int(n)} for c, n in zip(cats, counts)],
            "columns": columns, "metadata": metadata, "warnings": warnings}


def _group_stats(store: Path, codes: np.ndarray, n_groups: int, cols: np.ndarray,
                 n_genes: int) -> tuple[np.ndarray, np.ndarray]:
    """Mean X and fraction of cells with X > 0, per group (rows) and picked gene (columns)."""
    import zarr

    X = _open_zarr(store)["X"]
    sizes = np.bincount(codes, minlength=n_groups + 1).astype(np.float64)  # the last row: NA cells
    sums = np.zeros((n_groups + 1, len(cols)))
    hits = np.zeros((n_groups + 1, len(cols)))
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
    return sums[:n_groups] / sizes[:n_groups, None], hits[:n_groups] / sizes[:n_groups, None]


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
        cand = [r for r in _rows_of(table, name)  # file order: score, then z
                if r["tested"] and r["z"] is not None and r["log2fc"] is not None and r["log2fc"] > 0]
        for r in cand[:top]:
            if r["gene_id"] not in picks:
                picks[r["gene_id"]] = {"gene": r["gene"], "gene_id": r["gene_id"], "contrast": name}
    return list(picks.values())


def markers_dotplot(cluster_store: Path, groupby: str, picks: list[dict[str, Any]],
                    p_adjust: str | None, meta: Metadata | None = None) -> dict[str, Any]:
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
    codes, cats = group_codes(cluster_store, groupby, meta)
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
