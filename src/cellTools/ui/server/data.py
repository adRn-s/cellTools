"""Plot data: the columns binary format and the readers of what the tools wrote.

Columns format (``application/x-cellstudio-columns``): ``u32`` little-endian header length, a UTF-8
JSON header (space-padded so the data starts on a 4-byte boundary of the body), then the data.
``offset`` of a column is in bytes from the start of the data and 4-byte aligned.
"""
from __future__ import annotations

import csv
import json
import math
import struct
from dataclasses import dataclass
from pathlib import Path
from typing import Any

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


def qc_cells(path: Path) -> list[Column]:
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
    return [Column("total_counts", t), Column("n_genes", g), Column("pct_mt", _f32(mt)),
            Column("complexity", complexity),
            Column("pass_qc", np.array([_bool(x) for x in passed], dtype=np.uint8))]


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
    name = store.name.removesuffix(".zarr")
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
