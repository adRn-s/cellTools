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
from functools import lru_cache

from .state import Invalid

GROUPS = ["0", "1", "2", "3", "4", "5"]
SIZES = [812, 790, 1210, 655, 1543, 1970]          # cells per group, 6980 in all (contract example)
GENES = 300
MARKER_NAMES = ["Cd3e", "Cd4", "Cd8a", "Cd19", "Ms4a1", "Cd79a", "Lyz2", "Csf1r", "Itgam", "Ptprc", "Gzmb",
                "Nkg7", "Klrb1c", "Ncr1", "Hba-a1", "Hbb-bs", "Pf4", "Ppbp", "Itga2b", "Mki67", "Top2a", "Ccnb1",
                "Epcam", "Krt8", "Krt18", "Col1a1", "Col3a1", "Pecam1", "Cdh5", "Acta2"]
CAVEAT = ("p-values treat every cell as an independent sample, and the clusters were defined from the same data. "
          "Use them to rank genes, not as evidence for a population-level effect.")
ROW_KEYS = ["contrast", "group_a", "group_b", "gene", "gene_id", "n_a", "n_b", "pct_a", "pct_b", "mean_a", "mean_b",
            "log2fc", "z", "p", "p_adj", "tested", "p_adj_method"]
NULLABLE = ("z", "p", "p_adj")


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


def holm(p):
    m = len(p)
    order = sorted(range(m), key=lambda i: p[i])
    out, cur = [0.0] * m, 0.0
    for rank, i in enumerate(order, start=1):
        cur = max(cur, min(1.0, (m - rank + 1) * p[i]))
        out[i] = cur
    return out


def label(c):
    a = "+".join(c["a"])
    b = "rest" if c["b"] == "rest" else "+".join(c["b"])
    return "%s vs %s" % (a, b)


def check_contrasts(contrasts):
    """The PUT-time rules of contract section 5 (no group check: a stale contrast is kept and shown)."""
    if not isinstance(contrasts, list):
        raise Invalid("contrasts: a list of {a, b} is expected")
    for k, c in enumerate(contrasts, start=1):
        if not isinstance(c, dict) or set(c) != {"a", "b"}:
            raise Invalid("contrast %d: expected {a, b}" % k)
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


def normalise(contrasts):
    return [dict(a=[str(x) for x in c["a"]], b="rest" if c["b"] == "rest" else [str(x) for x in c["b"]])
            for c in contrasts]


def check_groups(contrasts):
    """The run-time rule: every group must exist (contract section 5, POST run is 422)."""
    for k, c in enumerate(contrasts, start=1):
        for g in c["a"] + ([] if c["b"] == "rest" else c["b"]):
            if g not in GROUPS:
                raise Invalid("contrast %d (%s): group '%s' does not exist in 'leiden' (have: %s to %s)"
                              % (k, label(c), g, GROUPS[0], GROUPS[-1]))


class Run:
    """The last markers run: parameters snapshot, the rows of every contrast in file order, the decisions."""

    def __init__(self, params: dict):
        self.p = dict(params)
        self.contrasts = normalise(params["contrasts"]) or [dict(a=[g], b="rest") for g in GROUPS]
        self.labels = [label(c) for c in self.contrasts]
        self.rows = {}
        for c, name in zip(self.contrasts, self.labels):
            self.rows[name] = self._rows(c)
        self.n_tested = {n: sum(r["tested"] for r in self.rows[n]) for n in self.labels}

    def _rows(self, c):
        p = self.p
        prof = profiles()
        a_idx = [GROUPS.index(g) for g in c["a"]]
        b_idx = [k for k in range(len(GROUPS)) if k not in a_idx] if c["b"] == "rest" else [GROUPS.index(g) for g in c["b"]]
        na, nb = sum(SIZES[k] for k in a_idx), sum(SIZES[k] for k in b_idx)
        rng = random.Random(zlib.crc32(label(c).encode()))
        stats = []
        for name, gid, mean, pct in prof:
            ma = sum(SIZES[k] * mean[k] for k in a_idx) / na
            mb = sum(SIZES[k] * mean[k] for k in b_idx) / nb
            pa = sum(SIZES[k] * pct[k] for k in a_idx) / na
            pb = sum(SIZES[k] * pct[k] for k in b_idx) / nb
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
                         "p_adj": _r(pa_j) if tested else None, "tested": tested, "p_adj_method": p["p_adjust"]})
        return rows

    def contrast_rows(self, name):
        return self.rows[name]

    def decisions(self):
        p = self.p
        cells = sum(SIZES)
        rows = sum(len(r) for r in self.rows.values())
        return {"schema": 1, "tool": "cellMarkers", "version": "0.0.0", "phase": "markers", "resolved": {}, "rules": {},
                "counts": {"cells": cells, "groups": len(GROUPS), "contrasts": len(self.labels), "rows": rows,
                           "genes_tested": dict(self.n_tested),
                           "significant": {n: sum(1 for r in self.rows[n] if r["p_adj"] is not None and r["p_adj"] < 0.05)
                                           for n in self.labels},
                           "cells_per_group": dict(zip(GROUPS, SIZES)),
                           "contrast_cells": {n: {"a": sum(SIZES[GROUPS.index(g)] for g in c["a"]),
                                                  "b": sum(SIZES[GROUPS.index(g)] for g in c["b"])
                                                  if c["b"] != "rest" else cells - sum(SIZES[GROUPS.index(g)] for g in c["a"])}
                                              for n, c in zip(self.labels, self.contrasts)}},
                "warnings": [],
                "diagnostics": {"test": "wilcoxon", "tie_correct": p["tie_correct"], "logfc_method": p["logfc_method"],
                                "p_adjust": p["p_adjust"],
                                "p_adjust_rule": "%s over all %d genes of the store; untested genes count as p = 1"
                                                 % ("Benjamini-Hochberg" if p["p_adjust"] == "bh" else "Holm", GENES),
                                "p_caveat": CAVEAT, "genes_in_store": GENES, "groupby": p["groupby"],
                                "min_pct": p["min_pct"], "min_logfc": p["min_logfc"], "only_pos": p["only_pos"],
                                "write_all": p["write_all"], "max_cells_per_group": p["max_cells_per_group"],
                                "zero_fraction": 0.87,
                                "p_underflow": sum(1 for r in self.rows[self.labels[0]] if r["p"] == 0),
                                "downsampled": {}, "table_tsv": "mock/06_markers.tsv", "table_csv": "mock/06_markers.csv"}}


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

    def groups(self, cluster_done: bool):
        if not cluster_done:
            raise KeyError("no cluster store: run cluster first")
        return {"groupby": "leiden", "n_cells": sum(SIZES),
                "groups": [{"id": g, "n": n} for g, n in zip(GROUPS, SIZES)]}

    def table(self, q):
        run = self.need()
        name = self.contrast(q)
        offset, limit = _int(q, "offset", 0, 0, None), _int(q, "limit", 100, 1, 1000)
        sort, order = _arg(q, "sort"), _arg(q, "order", "asc")
        if order not in ("asc", "desc"):
            raise Invalid("order: asc or desc")
        if sort is not None and sort not in ROW_KEYS[3:15]:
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
                for r in sorted((r for r in run.rows[name] if r["tested"] and r["log2fc"] > 0), key=lambda r: -r["z"]):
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
