"""Fake cellMarkers results for the mock: deterministic, shaped as markers_contract.md section 6.

A run snapshots its parameters (as the real tool does: the table is the last run's file), builds the
rows of every contrast once and serves the routes from them.
"""
from __future__ import annotations

import csv
import io
import math
import random
import re
import zlib
from collections import Counter
from functools import lru_cache

from .state import Invalid

GROUPS = ["0", "1", "2", "3", "4", "5"]
SIZES = [812, 790, 1210, 655, 1543, 1970]          # cells per group, 6980 in all (contract example)
GENES = 300
MARKER_NAMES = ["Cd3e", "Cd4", "Cd8a", "Cd19", "Ms4a1", "Cd79a", "Lyz2", "Csf1r", "Itgam", "Ptprc", "Gzmb",
                "Nkg7", "Klrb1c", "Ncr1", "Hba-a1", "Hbb-bs", "Pf4", "Ppbp", "Itga2b", "Mki67", "Top2a", "Ccnb1",
                "Epcam", "Krt8", "Krt18", "Col1a1", "Col3a1", "Pecam1", "Cdh5", "Acta2"]
SCORE_RULE = ("per contrast over genes with p_adj < 0.05: minmax((minmax(-log10 p_adj) * 3 + minmax(|log2fc|) * 7) "
              "* pct_a * (1 - pct_b)); empty elsewhere")
CAVEAT = ("p-values treat every cell as an independent sample, and the clusters were defined from the same data. "
          "Use them to rank genes, not as evidence for a population-level effect.")
ROW_KEYS = ["contrast", "group_a", "group_b", "gene", "gene_id", "n_a", "n_b", "pct_a", "pct_b", "mean_a", "mean_b",
            "log2fc", "z", "p", "p_adj", "score", "tested", "p_adj_method", "within"]
NULLABLE = ("z", "p", "p_adj", "score")


def _r(x):
    return None if x is None else float("%.7g" % x)


@lru_cache(maxsize=1)
def profiles():
    """Per gene: name, id, mean and detection fraction per group. Genes 0 to 29 are markers of groups 0 to 5."""
    rng = random.Random(20261215)
    out = []
    for i in range(GENES):
        name = MARKER_NAMES[i] if i < len(MARKER_NAMES) else "Gene%03d" % i
        gid = "ENSMUSG%011d" % (32093000 + 37 * i)
        base = rng.uniform(0.2, 1.6) if i < 290 else rng.uniform(0.002, 0.01)   # 290 to 299: almost never detected
        mean, pct = [], []
        for k in range(len(GROUPS)):
            m = base * rng.uniform(0.8, 1.25)
            if i < 30 and i // 5 == k:
                m = base * rng.uniform(4.0, 7.0) + 0.5
            mean.append(m)
            pct.append(min(0.97, 0.04 + 0.22 * m) if i < 290 else 0.01)
        out.append((name, gid, mean, pct))
    return out


def bh(p):
    m = len(p)
    order = sorted(range(m), key=lambda i: p[i])
    out, cur = [0.0] * m, 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        cur = min(cur, p[i] * m / rank)
        out[i] = min(1.0, cur)
    return out


def _minmax(v):
    lo, hi = min(v), max(v)
    return [(x - lo) / (hi - lo) if hi > lo else 0.0 for x in v]


def _order_scored(rows):
    """Aggregated score (contract section 3) on the rows of one contrast, then the file order of the real tool:
    scored rows by score, other tested rows by z, untested rows last."""
    sig = [r for r in rows if r["tested"] and r["p_adj"] < 0.05]
    if sig:
        sp = _minmax([-math.log10(max(r["p_adj"], 1e-300)) for r in sig])
        sl = _minmax([abs(r["log2fc"]) for r in sig])
        raw = _minmax([(a * 3 + b * 7) * r["pct_a"] * (1 - r["pct_b"]) for a, b, r in zip(sp, sl, sig)])
        for r, s in zip(sig, raw):
            r["score"] = _r(s)
    return sorted(rows, key=lambda r: (not r["tested"], r["score"] is None, -(r["score"] or 0), -(r["z"] or 0)))


def holm(p):
    m = len(p)
    order = sorted(range(m), key=lambda i: p[i])
    out, cur = [0.0] * m, 0.0
    for rank, i in enumerate(order, start=1):
        cur = max(cur, min(1.0, (m - rank + 1) * p[i]))
        out[i] = cur
    return out


def _avg(counts, vals, n):
    """Mean of `vals` (per store group) over the cells in `counts` (store group index -> cell count)."""
    return sum(m * vals[k] for k, m in counts.items()) / n


def column_info(name):
    """Cell counts per value (empty excluded) and the number of empty cells of a column."""
    vals = CELLS[name]
    return Counter(v for v in vals if v is not None), sum(v is None for v in vals)


def values_of(col):
    """The groups of a column in order: (id, cells)."""
    counts, _ = column_info(col)
    return [(g, counts[g]) for g in (GROUPS if col == "leiden" else sorted(counts))]


def columns(meta):
    """What groupby and 'Only inside' can use: the store's leiden, plus the metadata columns when a file is set."""
    out = []
    for name in ["leiden"] + (META_COLUMNS if meta else []):
        counts, na = column_info(name)
        usable = len(counts) <= MAX_GROUPS
        out.append({"name": name, "source": "store" if name == "leiden" else "metadata", "n_distinct": len(counts),
                    "na": na, "usable": usable,
                    "reason": None if usable else "%d distinct values; at most %d can be groups" % (len(counts), MAX_GROUPS)})
    return out


def within_text(c):
    w = c.get("within")
    return "%s=%s" % (w["column"], "+".join(w["ids"])) if w else ""


def label(c):
    a = "+".join(c["a"])
    b = "rest" if c["b"] == "rest" else "+".join(c["b"])
    w = within_text(c)
    return "%s vs %s" % (a, b) + (" in " + w if w else "")


def _contrast_cells(groupby, c):
    """(cell index, 'a' or 'b') of the cells in a contrast, after 'Only inside'. Empty cells are in neither side."""
    vals = CELLS[groupby]
    w = c.get("within")
    wv = CELLS[w["column"]] if w else None
    wset = set(w["ids"]) if w else None
    a, rest = set(c["a"]), c["b"] == "rest"
    b = set() if rest else set(c["b"])
    for i, v in enumerate(vals):
        if v is None or (wv is not None and wv[i] not in wset):
            continue
        if v in a:
            yield i, "a"
        elif rest or v in b:
            yield i, "b"


def side_counts(groupby, c):
    """Cells of side a and side b per store group index, after 'Only inside'."""
    ca, cb = Counter(), Counter()
    for i, side in _contrast_cells(groupby, c):
        (ca if side == "a" else cb)[LEIDEN[i]] += 1
    return ca, cb


def pseudobulk_profiles(groupby, c, min_cells):
    """edgeR profiles of a contrast: (kept samples a, kept samples b, dropped (sample, side, cells))."""
    counts = Counter()
    for i, side in _contrast_cells(groupby, c):
        if CELLS["sample"][i] is not None:
            counts[(CELLS["sample"][i], side)] += 1
    kept, dropped = {"a": 0, "b": 0}, []
    for s in sorted({x for x in SAMPLE if x is not None}):
        for side in "ab":
            n = counts[(s, side)]
            if n >= min_cells:
                kept[side] += 1
            else:
                dropped.append({"sample": s, "side": side, "cells": n})
    return kept["a"], kept["b"], dropped


def check_contrasts(contrasts):
    """The PUT-time rules of contract section 5 (no group check: a stale contrast is kept and shown)."""
    if not isinstance(contrasts, list):
        raise Invalid("contrasts: a list of {a, b} is expected")
    for k, c in enumerate(contrasts, start=1):
        if not isinstance(c, dict) or not {"a", "b"} <= set(c) <= {"a", "b", "within"}:
            raise Invalid("contrast %d: expected {a, b} with an optional within" % k)
        a = [str(x) for x in c["a"]] if isinstance(c["a"], list) else None
        if not a:
            raise Invalid("contrast %d: side a must be a non-empty list" % k)
        if c["b"] == "rest":
            b = "rest"
        elif isinstance(c["b"], list) and c["b"]:
            b = [str(x) for x in c["b"]]
        else:
            raise Invalid("contrast %d: side b must be a non-empty list or 'rest'" % k)
        if len(set(a)) != len(a) or (b != "rest" and len(set(b)) != len(b)):
            raise Invalid("contrast %d: duplicate group" % k)
        if b != "rest" and set(a) & set(b):
            raise Invalid("contrast %d: a group on both sides" % k)
        w = c.get("within")
        if w is not None:
            if not isinstance(w, dict) or set(w) != {"column", "ids"} or not isinstance(w["column"], str) \
                    or not isinstance(w["ids"], list):
                raise Invalid("contrast %d: within expects {column, ids}" % k)
            if len({str(x) for x in w["ids"]}) != len(w["ids"]):
                raise Invalid("contrast %d: duplicate id in within" % k)


def engines():
    """GET data/markers/engines: the mock image has every R engine (contract section 10)."""
    return {"rscript": "/mock/bin/Rscript", "r": "4.5.3", "mast": "1.36.0", "edger": "4.10.7"}


def check_params(values, current):
    """PUT-time rules: the metadata path, groupby (a usable column), and the contrasts (contract sections 5 and 9)."""
    if values.get("metadata") and "missing" in values["metadata"]:
        raise Invalid("metadata: file not found: %s" % values["metadata"])
    if "metadata" in values or "groupby" in values:
        meta = values.get("metadata", current.get("metadata"))
        groupby = values.get("groupby", current.get("groupby")) or "leiden"
        known = {c["name"]: c for c in columns(meta)}
        if groupby not in known:
            raise Invalid("groupby: no column '%s'%s" % (groupby, "" if meta else " (no metadata file is set)"))
        if not known[groupby]["usable"]:
            raise Invalid("groupby: '%s' cannot group: %s" % (groupby, known[groupby]["reason"]))
    test, sample = values.get("test", current.get("test")), values.get("sample", current.get("sample"))
    if test == "pseudobulk" and ("sample" in values or "test" in values or "metadata" in values):
        if not sample:
            raise Invalid("sample: pseudobulk needs a sample column")
        known = {c["name"]: c for c in columns(values.get("metadata", current.get("metadata")))}
        if sample not in known or not known[sample]["usable"]:
            reason = known[sample]["reason"] if sample in known else "no such column"
            raise Invalid("sample: '%s' cannot give samples: %s" % (sample, reason))
    if "contrasts" in values:
        check_contrasts(values["contrasts"])


def normalise(contrasts):
    return [dict(a=[str(x) for x in c["a"]], b="rest" if c["b"] == "rest" else [str(x) for x in c["b"]],
                 within=({"column": c["within"]["column"], "ids": [str(x) for x in c["within"]["ids"]]}
                         if c.get("within") else None))
            for c in contrasts]


def check_groups(params):
    """The run-time rule: every group and 'Only inside' id must exist, and each side keeps cells (contract section 5)."""
    groupby = params.get("groupby") or "leiden"
    ids = {g for g, _ in values_of(groupby)}
    known = {x["name"]: x for x in columns(params.get("metadata"))}
    for k, c in enumerate(normalise(params["contrasts"]), start=1):
        name = label(c)
        for g in c["a"] + ([] if c["b"] == "rest" else c["b"]):
            if g not in ids:
                raise Invalid("contrast %d (%s): group '%s' does not exist in '%s' (have: %s)"
                              % (k, name, g, groupby, ", ".join(sorted(ids))))
        w = c["within"]
        if w:
            if not w["ids"]:
                raise Invalid("contrast %d (%s): 'Only inside' needs at least one id, or remove it" % (k, name))
            if w["column"] not in known or not known[w["column"]]["usable"]:
                raise Invalid("contrast %d (%s): 'Only inside' column '%s' is not usable" % (k, name, w["column"]))
            have = {g for g, _ in values_of(w["column"])}
            for i in w["ids"]:
                if i not in have:
                    raise Invalid("contrast %d (%s): 'Only inside' id '%s' does not exist in '%s'"
                                  % (k, name, i, w["column"]))
        ca, cb = side_counts(groupby, c)
        if not sum(ca.values()) or not sum(cb.values()):
            raise Invalid("contrast %d (%s): a side has no cells after 'Only inside'" % (k, name))
        if params.get("test") == "pseudobulk":
            na, nb, _ = pseudobulk_profiles(groupby, c, params.get("min_cells", 10))
            if min(na, nb) < 3:
                raise Invalid("contrast %d (%s): pseudobulk needs at least 3 samples per side (a: %d, b: %d)"
                              % (k, name, na, nb))

MAX_GROUPS = 100  # a column with more distinct values cannot be a groupby (contract section 9)
SMALL_SIDE = 300  # a side with fewer cells gets a warning
META_COLUMNS = ["sample", "condition", "well"]

# Cell-level data of the mock store. LEIDEN is the store group index of each cell. The metadata columns
# are made up here; `None` is an empty value (NA). `well` has 120 values, so it is listed but not usable.
LEIDEN = [k for k, n in enumerate(SIZES) for _ in range(n)]
_rng = random.Random(3)
SAMPLE = [_rng.choice(["S1", "S2", "S3"]) for _ in LEIDEN]
_rng = random.Random(5)
CONDITION = [None if i % 775 == 0 else _rng.choice(["ctrl", "treated"]) for i in range(len(LEIDEN))]
WELL = ["W%03d" % (i % 120) for i in range(len(LEIDEN))]
CELLS = {"leiden": [str(k) for k in LEIDEN], "sample": SAMPLE, "condition": CONDITION, "well": WELL}


class Run:
    """The last markers run: parameters snapshot, the rows of every contrast in file order, the decisions."""

    def __init__(self, params: dict):
        self.p = dict(params)
        self.groupby = params.get("groupby") or "leiden"
        self.contrasts = normalise(params["contrasts"]) or [dict(a=[g], b="rest", within=None) for g, _ in values_of(self.groupby)]
        self.labels = [label(c) for c in self.contrasts]
        self.rows = {}
        self.sides = {}
        for c, name in zip(self.contrasts, self.labels):
            ca, cb = side_counts(self.groupby, c)
            self.sides[name] = (sum(ca.values()), sum(cb.values()))
            self.rows[name] = self._rows(c, ca, cb)
        self.n_tested = {n: sum(r["tested"] for r in self.rows[n]) for n in self.labels}
        self.warnings = [f'contrast "{n}": side {side} has {k} cells (fewer than {SMALL_SIDE}); the test is weak'
                         for n, sides in self.sides.items() for side, k in zip("ab", sides) if k < SMALL_SIDE]
        self.pseudobulk = {}
        if params.get("test") == "pseudobulk":
            for c, name in zip(self.contrasts, self.labels):
                na, nb, dropped = pseudobulk_profiles(self.groupby, c, params.get("min_cells", 10))
                self.pseudobulk[name] = {"samples_a": na, "samples_b": nb, "dropped": dropped}

    def _rows(self, c, ca, cb):
        p = self.p
        prof = profiles()
        na, nb = sum(ca.values()), sum(cb.values())
        rng = random.Random(zlib.crc32(label(c).encode()))
        stats = []
        for name, gid, mean, pct in prof:
            ma, mb = _avg(ca, mean, na), _avg(cb, mean, nb)
            pa, pb = _avg(ca, pct, na), _avg(cb, pct, nb)
            l2 = math.log2(ma + 1) - math.log2(mb + 1)
            tested = max(pa, pb) >= p["min_pct"] and (l2 >= p["min_logfc"] if p["only_pos"] else abs(l2) >= p["min_logfc"])
            # the strongest marker of the store gets a z large enough for p to underflow to 0 (erfc)
            z = (l2 * math.sqrt(min(na, nb)) * 0.35 + rng.gauss(0, 0.8)) * (4 if name == prof[0][0] else 1) if tested else None
            pv = math.erfc(abs(z) / math.sqrt(2)) if tested else 1.0
            stats.append((name, gid, na, nb, pa, pb, ma, mb, l2, z, pv, tested))
        adj = bh if p["p_adjust"] == "bh" else holm
        padj = adj([s[10] for s in stats])            # all genes of the store; untested count as p = 1
        rows = []
        for (name, gid, na, nb, pa, pb, ma, mb, l2, z, pv, tested), pa_j in zip(stats, padj):
            if not tested and not p["write_all"]:
                continue
            rows.append({"contrast": label(c), "group_a": "+".join(c["a"]),
                         "group_b": "rest" if c["b"] == "rest" else "+".join(c["b"]),
                         "gene": name, "gene_id": gid, "n_a": na, "n_b": nb,
                         "pct_a": _r(pa), "pct_b": _r(pb), "mean_a": _r(ma), "mean_b": _r(mb),
                         "log2fc": _r(l2), "z": _r(z), "p": _r(pv) if tested else None,
                         "p_adj": _r(pa_j) if tested else None, "score": None, "tested": tested,
                         "p_adj_method": p["p_adjust"], "within": within_text(c)})
        return _order_scored(rows)

    def contrast_rows(self, name):
        return self.rows[name]

    def test_diagnostic(self):
        """diagnostics.test (contract section 10): the plain name for wilcoxon, else the R engine record (mock values)."""
        p = self.p
        if p.get("test", "wilcoxon") == "wilcoxon":
            return "wilcoxon"
        if p["test"] == "mast":
            return {"name": "mast", "r": "4.5.3", "package": "MAST", "version": "1.36.0", "model": "~group+cdr",
                    "failed_genes": 0, "rule": "MAST hurdle model ~group+cdr, likelihood-ratio test on the group (mock)"}
        design = "~group" if p.get("design") == "group" else "~sample+group"
        return {"name": "pseudobulk", "r": "4.5.3", "package": "edgeR", "version": "4.10.7", "sample": p["sample"],
                "design": design, "min_cells": p.get("min_cells", 10),
                "rule": "edgeR QL F-test on the group coefficient, raw counts summed per (sample, side) (mock)"}

    def decisions(self):
        p = self.p
        cells = sum(n for _, n in values_of(self.groupby))
        rows = sum(len(r) for r in self.rows.values())
        return {"schema": 1, "tool": "cellMarkers", "version": "0.0.0", "phase": "markers", "resolved": {}, "rules": {},
                "counts": {"cells": cells, "groups": len(values_of(self.groupby)), "contrasts": len(self.labels), "rows": rows,
                           "genes_tested": dict(self.n_tested),
                           "significant": {n: sum(1 for r in self.rows[n] if r["p_adj"] is not None and r["p_adj"] < 0.05)
                                           for n in self.labels},
                           "cells_per_group": dict(values_of(self.groupby)),
                           "contrast_cells": {n: {"a": na, "b": nb} for n, (na, nb) in self.sides.items()}},
                "warnings": self.warnings,
                "diagnostics": {"test": self.test_diagnostic(), "tie_correct": p["tie_correct"],
                                **({"pseudobulk": self.pseudobulk} if p.get("test") == "pseudobulk" else {}),
                                "logfc_method": p["logfc_method"],
                                "p_adjust": p["p_adjust"],
                                "p_adjust_rule": "%s over all %d genes of the store; untested genes count as p = 1"
                                                 % ("Benjamini-Hochberg" if p["p_adjust"] == "bh" else "Holm", GENES),
                                "score_rule": SCORE_RULE,
                                "p_caveat": CAVEAT, "genes_in_store": GENES, "groupby": p["groupby"],
                                "min_pct": p["min_pct"], "min_logfc": p["min_logfc"], "only_pos": p["only_pos"],
                                "write_all": p["write_all"], "max_cells_per_group": p["max_cells_per_group"],
                                "zero_fraction": 0.87,
                                "p_underflow": sum(1 for r in self.rows[self.labels[0]] if r["p"] == 0),
                                "downsampled": {n: {s: [c, cap] for s, c in zip("ab", ab) if c > cap}
                                                for n, ab in self.sides.items()
                                                if (cap := p["max_cells_per_group"]) and any(c > cap for c in ab)},
                                "table_tsv": "mock/06_markers.tsv", "table_csv": "mock/06_markers.csv",
                                **({"metadata": {"path": p["metadata"], "rows": cells + 20, "columns": ["sample", "condition"],
                                                 "na": {"sample": 0, "condition": 0}}} if p.get("metadata") else {})}}


class Api:
    """The GET routes of contract section 6 over the last Run (None: no run yet)."""

    def __init__(self, run):
        self.run = run

    def need(self):
        if self.run is None:
            raise KeyError("no markers table yet: run markers first")
        return self.run

    def contrast(self, q):
        run = self.need()
        name = _arg(q, "contrast")
        if name is None:
            return run.labels[0]
        if name not in run.rows:
            raise KeyError("no contrast '%s'; have: %s" % (name, ", ".join(run.labels)))
        return name

    def groups(self, cluster_done: bool, groupby: str, meta: str | None):
        """Groups of a column (contract section 9). Without a metadata file only the store's leiden is a column."""
        if not cluster_done:
            raise KeyError("no cluster store: run cluster first")
        known = {c["name"]: c for c in columns(meta)}
        if groupby not in known:
            raise Invalid("groupby: no column '%s'" % groupby)
        out = {"groupby": groupby, "n_cells": sum(SIZES), "columns": columns(meta),
               "groups": [{"id": g, "n": n} for g, n in values_of(groupby)],
               "metadata": None, "warnings": []}
        if meta:
            out["metadata"] = {"path": meta, "rows": sum(SIZES) + 20, "extra_rows": 20, "missing_cells": 0}
            na = known[groupby]["na"]
            if na:
                out["warnings"].append("%d cells have no value in '%s' and are in no group" % (na, groupby))
        return out

    def table(self, q):
        run = self.need()
        name = self.contrast(q)
        offset, limit = _int(q, "offset", 0, 0, None), _int(q, "limit", 100, 1, 1000)
        sort, order = _arg(q, "sort"), _arg(q, "order", "asc")
        if order not in ("asc", "desc"):
            raise Invalid("order: asc or desc")
        if sort is not None and sort not in ROW_KEYS[3:16]:
            raise Invalid("sort: unknown column %s" % sort)
        rows = list(run.rows[name])
        text = (_arg(q, "q") or "").lower()
        if text:
            rows = [r for r in rows if text in r["gene"].lower() or text in r["gene_id"].lower()]
        direction = _arg(q, "direction", "both")
        if direction not in ("up", "down", "both"):
            raise Invalid("direction: up, down or both")
        if direction == "up":
            rows = [r for r in rows if r["log2fc"] > 0]
        elif direction == "down":
            rows = [r for r in rows if r["log2fc"] < 0]
        mab = _float(q, "min_abs_log2fc", 0.0)
        if mab is not None:
            rows = [r for r in rows if abs(r["log2fc"]) >= mab]
        mpa = _float(q, "max_p_adj", 1.0)
        rows = [r for r in rows if r["p_adj"] is not None and r["p_adj"] <= mpa]
        mpct = _float(q, "min_pct", 0.0)
        rows = [r for r in rows if max(r["pct_a"], r["pct_b"]) >= mpct]
        tested = _arg(q, "tested")
        if tested not in (None, "true", "false"):
            raise Invalid("tested: true or false")
        if tested == "true":
            rows = [r for r in rows if r["tested"]]
        if sort is not None:
            rows = _sort(rows, sort, order == "desc")
        elif order == "desc":
            rows = rows[::-1]
        return {"contrast": name, "contrasts": run.labels, "p_adjust": run.p["p_adjust"], "p_caveat": CAVEAT,
                "total": len(rows), "offset": offset, "limit": limit, "rows": rows[offset:offset + limit]}

    def volcano(self, q):
        run = self.need()
        name = self.contrast(q)
        rows = run.rows[name]
        nl = [300.0 if r["p_adj"] == 0 else (0.0 if r["p_adj"] is None else _r(min(300.0, -math.log10(r["p_adj"])))) for r in rows]
        return {"contrast": name, "p_adjust": run.p["p_adjust"], "min_logfc": run.p["min_logfc"], "n": len(rows),
                "gene": [r["gene"] for r in rows], "gene_id": [r["gene_id"] for r in rows],
                "log2fc": [r["log2fc"] for r in rows], "neglog10_p_adj": nl,
                "z": [r["z"] for r in rows], "tested": [r["tested"] for r in rows]}

    def dotplot(self, q):
        run = self.need()
        prof = {p[1]: p for p in profiles()}
        genes = []
        genes_arg = _arg(q, "genes")
        if genes_arg is not None:
            for gid in genes_arg.split(","):
                if gid not in prof:
                    raise Invalid("genes: unknown gene_id %s" % gid)
                genes.append({"gene": prof[gid][0], "gene_id": gid, "contrast": None})
        else:
            top = _int(q, "top", 5, 1, 20)
            for name in run.labels:
                picked = 0
                for r in (r for r in run.rows[name] if r["tested"] and r["log2fc"] > 0):
                    if picked == top:
                        break
                    if any(g["gene_id"] == r["gene_id"] for g in genes):
                        continue
                    genes.append({"gene": r["gene"], "gene_id": r["gene_id"], "contrast": name})
                    picked += 1
        return {"groupby": "leiden", "groups": GROUPS, "p_adjust": run.p["p_adjust"], "genes": genes,
                "mean": [[_r(x) for x in prof[g["gene_id"]][2]] for g in genes],
                "pct": [[_r(x) for x in prof[g["gene_id"]][3]] for g in genes]}

    def export(self, fmt, q):
        run = self.need()
        if fmt not in ("tsv", "csv"):
            raise Invalid("fmt: tsv or csv")
        sep = "\t" if fmt == "tsv" else ","
        name = _arg(q, "contrast")
        if name is None:
            rows = [r for n in run.labels for r in run.rows[n]]
            fname = "markers.%s" % fmt
        else:
            name = self.contrast(q)
            rows = run.rows[name]
            fname = "markers_%s.%s" % (re.sub(r"[^A-Za-z0-9]", "_", name), fmt)
        buf = io.StringIO()
        w = csv.writer(buf, delimiter=sep, lineterminator="\n")
        w.writerow(ROW_KEYS)
        for r in rows:
            w.writerow(["" if r[k] is None else (str(r[k]) if not isinstance(r[k], bool) else
                                                  ("TRUE" if r[k] else "FALSE")) for k in ROW_KEYS])
        return buf.getvalue().encode(), fname


def _arg(q, k, default=None):
    v = q.get(k)
    return v[0] if v else default


def _int(q, k, default, lo, hi):
    v = _arg(q, k)
    if v is None:
        return default
    try:
        n = int(v)
    except ValueError:
        raise Invalid("%s: an integer is expected" % k)
    if n < lo or (hi is not None and n > hi):
        raise Invalid("%s: out of range" % k)
    return n


def _float(q, k, default):
    v = _arg(q, k)
    if v is None:
        return default
    try:
        return float(v)
    except ValueError:
        raise Invalid("%s: a number is expected" % k)


def _sort(rows, key, desc):
    have = [r for r in rows if r[key] is not None]
    miss = [r for r in rows if r[key] is None]
    have.sort(key=lambda r: r[key], reverse=desc)
    return have + miss
