"""Merge the per-notebook result files (in $TMPDIR/umaprs/results) into docs/benchmarks/umap_rs_eval.tsv (long format).

columns: dataset experiment tool variant k min_dist init seed threads metric value
experiments: reference (PCA-space silhouettes), ablation, seeds, sweep, graph_check, timing
"""
import os
from pathlib import Path

import pandas as pd

R = Path(os.environ.get("TMPDIR", "/tmp")) / "umaprs" / "results"
OUT = Path(__file__).resolve().parent / "umap_rs_eval.tsv"
cols = ["dataset", "experiment", "tool", "variant", "k", "min_dist", "init", "seed", "threads", "metric", "value"]
parts = []
for ds in ("brain10k", "bmmc", "pbmc3k"):
    f = R / f"{ds}.tsv"
    if f.exists():
        parts.append(pd.read_csv(f, sep="\t"))
g = pd.read_csv(R / "graph_check.tsv", sep="\t")
for _, r in g.iterrows():
    for m in ("edges_umap_learn", "edges_umap_rs", "weight_sum_umap_learn", "weight_sum_umap_rs", "rel_diff"):
        parts.append(pd.DataFrame([dict(dataset=r.dataset, experiment="graph_check", tool="umap-learn" if m.endswith("learn") else ("umap-rs" if m.endswith("rs") else "both"), variant="fuzzy graph", k=r.k, min_dist=r.min_dist, metric=m, value=r[m])]))
t = pd.read_csv(R / "timing.tsv", sep="\t")
for _, r in t.iterrows():
    for m in ("layout_s", "wall_s", "peak_rss_mb", "sgd_s", "graph_s", "init_s", "import_s", "jit_s", "rss_before_fit_mb"):
        if pd.notna(r[m]):
            parts.append(pd.DataFrame([dict(dataset=r.dataset, experiment="timing", tool=r.tool, variant=f"n={r.n}", threads=r.threads, metric=m, value=r[m])]))
df = pd.concat(parts, ignore_index=True)
for c in cols:
    if c not in df:
        df[c] = ""
df = df[cols]
df["value"] = df["value"].astype(float).round(6)
df.to_csv(OUT, sep="\t", index=False)
print(len(df), "rows ->", OUT)
