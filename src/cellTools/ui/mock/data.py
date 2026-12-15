"""Fixtures of the mock API: real QC metrics of the martzloff sample, the rest fabricated.

Everything here is stdlib only (the mock runs on any Python 3.9+).
"""
from __future__ import annotations

import gzip
import json
import math
import random
import struct
from pathlib import Path

FIX = Path(__file__).parent / "fixtures"
QC_COLUMNS = ("total_counts", "n_genes", "pct_mt", "complexity")


def load_cells() -> dict[str, list[float]]:
    """The per-cell metrics of cellQC-rna on the martzloff mouse sample (7022 cells)."""
    lines = gzip.decompress((FIX / "qc_cells.tsv.gz").read_bytes()).decode().splitlines()
    cols: dict[str, list[float]] = {k: [] for k in QC_COLUMNS}
    for line in lines[1:]:
        for k, v in zip(QC_COLUMNS, line.split("\t")):
            cols[k].append(float(v))
    return cols


MARKERS_CAVEAT_GUIDE = "p-values treat every cell as an independent sample; use them to rank genes."


def _spec(title, default, flag, status, rule, guide, **extra):
    s = {"title": title, "default": default, "flag": flag, "guide": guide,
         "recommend": {"status": status, "rule": rule}}
    s.update(extra)
    return s


# Fallback for fixtures/schema.json until gen_schema.py regenerates it with the Markers model
# (markers_contract.md section 5). Used only when the fixture has no markers phase.
MARKERS_PROPS = {
    "groupby": _spec("Groupby", "leiden", "--groupby", "default", "the cluster ids", "Cluster column to group cells by.", type="string"),
    "contrasts": _spec("Contrasts", [], "--contrast", "none", "[] = every cluster against the rest",
                       "Free sets of clusters: a vs b, or a vs rest. Empty list: every cluster against the rest.",
                       type="array", items={"$ref": "#/$defs/Contrast"}),
    "test": _spec("Test", "wilcoxon", "--test", "default", "rank-sum, tie-corrected", "Rank-sum test.", enum=["wilcoxon"], type="string"),
    "tie_correct": _spec("Tie correction", True, "--tie-correct", "studio-default",
                         "R wilcox.test behaviour; False = scanpy default", "Correct the rank-sum test for ties.", type="boolean"),
    "logfc_method": _spec("logFC method", "seurat", "--logfc-method", "default", "Seurat avg_log2FC",
                          "Log2 fold-change formula.", enum=["seurat", "scanpy"], type="string"),
    "min_logfc": _spec("Min log2 fold-change", 0.25, "--min-logfc", "default", "Seurat logfc.threshold",
                       "Genes below this log2 fold-change are not tested.", type="number", minimum=0),
    "min_pct": _spec("Min detection fraction", 0.08, "--min-pct", "studio-default",
                     "between Seurat 0.1 and the original analysis 0.05",
                     "Genes detected in fewer than this fraction of cells in both sides are not tested.",
                     type="number", minimum=0, maximum=1),
    "only_pos": _spec("Positive only", True, "--only-pos", "studio-default",
                      "positive markers only (Seurat only.pos is false; a contrast a vs b then lists only genes higher in a)",
                      "Only genes higher in side a are tested.", type="boolean"),
    "max_cells_per_group": {"title": "Max cells per group", "default": None, "flag": "--max-cells-per-group",
                            "guide": "Downsample each group to this many cells.", "recommend": {"status": "none", "rule": ""},
                            "anyOf": [{"type": "integer", "minimum": 1}, {"type": "null"}]},
    "p_adjust": _spec("p-value adjustment", "bh", "--p-adjust", "studio-default", "BH",
                      "bh: Benjamini-Hochberg. holm: Holm, stricter. Both run over all genes of the store. " + MARKERS_CAVEAT_GUIDE,
                      enum=["bh", "holm"], type="string"),
    "write_all": _spec("Write all genes", False, "--write-all", "none", "",
                       "Also write genes that are not tested, with tested = false.", type="boolean"),
}


def load_schema() -> dict:
    d = json.loads((FIX / "schema.json").read_text())
    info = dict(d["info"])
    defaults = d["defaults"]
    if "markers" not in info["phases"]:
        info["phases"] = info["phases"] + ["markers"]
        schema = dict(info["schema"])
        schema["$defs"] = dict(schema["$defs"], Markers={"title": "Markers", "type": "object", "additionalProperties": False,
                                                          "properties": MARKERS_PROPS},
                               Contrast={"title": "Contrast", "type": "object", "required": ["a", "b"],
                                         "properties": {"a": {"type": "array", "items": {"type": "string"}},
                                                        "b": {"anyOf": [{"type": "array", "items": {"type": "string"}},
                                                                        {"const": "rest"}]}}})
        schema["properties"] = dict(schema["properties"], markers={"$ref": "#/$defs/Markers"})
        info["schema"] = schema
        info["fields"] = dict(info["fields"], markers=[dict(name=k, **{x: v[x] for x in v if x != "title"})
                                                      for k, v in MARKERS_PROPS.items()])
        defaults = dict(defaults, status=dict(defaults["status"], markers="open"),
                        markers={k: v["default"] for k, v in MARKERS_PROPS.items()})
    return dict(info, defaults=defaults)


def scale_cells(cells: dict[str, list[float]], n: int, seed: int = 1) -> dict[str, list[float]]:
    """Resample the real cells to ``n`` cells with a little noise (to test 100k cells)."""
    rnd = random.Random(seed)
    m = len(cells["total_counts"])
    out: dict[str, list[float]] = {k: [] for k in QC_COLUMNS}
    for _ in range(n):
        i = rnd.randrange(m)
        f = math.exp(rnd.gauss(0, 0.08))
        tc = max(2.0, round(cells["total_counts"][i] * f))
        ng = max(1.0, min(tc, round(cells["n_genes"][i] * f)))
        out["total_counts"].append(tc)
        out["n_genes"].append(ng)
        out["pct_mt"].append(max(0.0, cells["pct_mt"][i] * math.exp(rnd.gauss(0, 0.1))))
        out["complexity"].append(math.log10(ng) / math.log10(tc) if tc > 1 else 0.0)
    return out


def encode_columns(n: int, columns: list[tuple]) -> bytes:
    """application/x-cellstudio-columns. ``columns``: (name, dtype, values[, categories])."""
    fmt = dict(float32="f", uint16="H", uint8="B")
    header_cols, blobs, off = [], [], 0
    for col in columns:
        name, dtype, values = col[:3]
        raw = struct.pack("<%d%s" % (len(values), fmt[dtype]), *values)
        raw += b"\0" * (-len(raw) % 4)
        entry = dict(name=name, dtype=dtype, offset=off)
        if len(col) > 3:
            entry["categories"] = col[3]
        header_cols.append(entry)
        blobs.append(raw)
        off += len(raw)
    head = json.dumps(dict(n=n, columns=header_cols)).encode()
    head += b" " * (-(4 + len(head)) % 4)  # data starts 4-byte aligned
    return struct.pack("<I", len(head)) + head + b"".join(blobs)


def make_scree(n_pcs: int = 50, seed: int = 3) -> dict:
    rnd = random.Random(seed)
    var = [0.09 * math.exp(-k / 4.5) + 0.012 * math.exp(-k / 25) + 0.0035 + rnd.random() * 0.0004
           for k in range(n_pcs)]
    total = sum(var)
    var = [v / total for v in var]
    elbow, asym, jack = 11, 18, 22
    rows = []
    for k, v in enumerate(var):
        p = 10 ** (-12 + k * 0.6) if k < jack else min(1.0, 0.05 + rnd.random() * 0.9)
        rows.append(dict(pc=k + 1, variance_ratio=v, cum_variance_ratio=sum(var[:k + 1]),
                         is_elbow=(k + 1 == elbow) or None, jackstraw_p=min(1.0, p), jackstraw_stat=None,
                         selected_jackstraw=(k + 1 <= jack)))
    return dict(rows=rows, n_pcs=n_pcs, n_pcs_elbow=elbow, n_pcs_asymptote=asym, n_pcs_jackstraw=jack)


def make_sweep(rmin: float = 0.2, rmax: float = 2.0, step: float = 0.2, seeds: int = 5,
               auto: bool = True) -> list[dict]:
    """Criterion rows. ``auto``: the rows of an auto-resolution run (they carry ``chosen``); otherwise an
    explore sweep, whose stability is only there with 2 or more seeds."""
    rows = []
    n = int((rmax - rmin) / step + 1e-9) + 1 if step > 0 and rmax >= rmin else 0
    for i in range(n):
        res = rmin + i * step     # unrounded, like the real tool (0.6000000000000001)
        ari = max(0.3, 0.99 - 0.045 * i * (0.2 / step) ** 0.5) if seeds >= 2 else None
        row = dict(resolution=res, clusters=int(5 + 1.6 * i * step / 0.2 + 2 * (i > 0)), clusters_sd=0.4 if seeds >= 2 else 0.0,
                   mean_pairwise_ari=ari, min_pairwise_ari=None if ari is None else round(ari - 0.04, 3),
                   modularity=0.80 - 0.012 * i)
        if auto:
            row["chosen"] = abs(res - 0.6) < 1e-6
        rows.append(row)
    return rows


def make_doublet_hist(threshold: float = 0.31, seed: int = 4) -> dict:
    rnd = random.Random(seed)
    nb = 40
    bins = []
    for i in range(nb):
        lo, hi = i / nb, (i + 1) / nb
        c = (lo + hi) / 2
        obs = 2300 * math.exp(-((c - 0.12) / 0.08) ** 2) + 190 * math.exp(-((c - 0.5) / 0.1) ** 2)
        sim = 120 * math.exp(-((c - 0.2) / 0.1) ** 2) + 900 * math.exp(-((c - 0.55) / 0.12) ** 2)
        bins.append(dict(lo=lo, hi=hi, observed=round(obs + rnd.random() * 20),
                         simulated=round(sim + rnd.random() * 10)))
    return dict(bins=bins, threshold=threshold)


def make_doublet_scores(n: int, threshold: float, seed: int = 5) -> list[float]:
    rnd = random.Random(seed)
    out = []
    for _ in range(n):
        if rnd.random() < 0.92:
            out.append(min(0.99, max(0.0, rnd.gauss(0.13, 0.07))))
        else:
            out.append(min(0.99, max(0.0, rnd.gauss(0.5, 0.1))))
    return out


def make_umap(cells: dict[str, list[float]], k: int = 9, seed: int = 6) -> dict:
    """Blobs on a ring; cluster assignment is independent of the QC metrics."""
    rnd = random.Random(seed)
    n = len(cells["total_counts"])
    centers = [(8 * math.cos(2 * math.pi * i / k), 6 * math.sin(2 * math.pi * i / k)) for i in range(k)]
    weights = [1.0 / (1 + i * 0.5) for i in range(k)]
    x, y, cl = [], [], []
    for _ in range(n):
        c = rnd.choices(range(k), weights)[0]
        s = 1.0 + 0.1 * c
        x.append(centers[c][0] + rnd.gauss(0, s))
        y.append(centers[c][1] + rnd.gauss(0, s))
        cl.append(c)
    return dict(x=x, y=y, cluster=cl, categories=[str(i) for i in range(k)])


REMOVED_BY = ["pass", "min_genes", "max_genes", "min_counts", "max_counts", "min_complexity",
              "min_pct_mt", "max_pct_mt", "several"]
# gate -> (metric, passes?); max_pct_mt is strict, as in cellQC-rna
_GATES = {"min_genes": ("n_genes", lambda v, t: v >= t), "max_genes": ("n_genes", lambda v, t: v <= t),
          "min_counts": ("total_counts", lambda v, t: v >= t), "max_counts": ("total_counts", lambda v, t: v <= t),
          "min_complexity": ("complexity", lambda v, t: v >= t), "min_pct_mt": ("pct_mt", lambda v, t: v >= t),
          "max_pct_mt": ("pct_mt", lambda v, t: v < t)}


def removed_by(cells: dict[str, list[float]], thresholds: dict) -> list[int]:
    """The code of the one gate that removes each cell (REMOVED_BY index), 8 if several, 0 if it passes."""
    out = []
    for i in range(len(cells["total_counts"])):
        bad = [g for g, (m, ok) in _GATES.items() if thresholds.get(g) is not None and not ok(cells[m][i], thresholds[g])]
        out.append(0 if not bad else REMOVED_BY.index(bad[0]) if len(bad) == 1 else REMOVED_BY.index("several"))
    return out
