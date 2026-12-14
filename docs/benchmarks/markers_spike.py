#!/usr/bin/env python
"""Spike: marker genes per cluster, scanpy rank_genes_groups against a prototype Rust Wilcoxon.

Not part of cellTools. Runs a real chain (qc, features, graph, cluster; cluster resolution 0.4) on the
martzloff mouse sample, dumps the log-normalised matrix and the Leiden labels of the cluster store,
then runs, on identical input:

* scanpy ``rank_genes_groups(method="wilcoxon")`` one-vs-rest (``tie_correct`` False, its default, and
  True) and one cluster against another;
* ``docs/benchmarks/markers_spike.rs`` (built here under WORKDIR, uses rayon + libm from the offline
  cargo registry): one pass per gene over the CSC matrix, all clusters at once.

and reports runtime, peak memory (``/usr/bin/time``), top-50 agreement per cluster, tie handling, the
normal approximation and the p-value correction. Prints Markdown; ``--report FILE`` also saves it.

    uv run --offline --extra test --extra ui python docs/benchmarks/markers_spike.py $TMPDIR/markers_spike \
        --rust-bin $TMPDIR/cargo-target-markers-design/release --threads 8

The machine is shared: timings are wall clock under load, repeat them before quoting.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
H5_REL = ("data/martzloff/resources/raw_data/counts_EU056361/SCF-GFP_mouse_digest_cells/outs/"
          "filtered_feature_bc_matrix.h5")
TOP = 50
CELLS_PAIR = ("0", "1")  # overridden by the two largest clusters


# ---------------------------------------------------------------------------------- child: scanpy
def child_scanpy(a: argparse.Namespace) -> None:
    """Run one scanpy call on the dumped matrix and write its table (no timing of the load)."""
    import anndata as ad
    import scanpy as sc
    import scipy.sparse as sp

    d = Path(a.dump)
    nc, ng, _ = map(int, (d / "meta.txt").read_text().split())
    x = sp.csr_matrix((np.fromfile(d / "data.f32", "<f4"), np.fromfile(d / "indices.u32", "<u4"),
                       np.fromfile(d / "indptr.u64", "<u8")), shape=(nc, ng))
    names = (d / "genes.txt").read_text().split("\n")[:ng]
    labels = np.fromfile(d / "labels.u16", "<u2").astype(str)
    adata = ad.AnnData(x, obs=pd.DataFrame({"cl": pd.Categorical(labels)}, index=[str(i) for i in range(nc)]),
                       var=pd.DataFrame(index=names))
    kw = dict(method="wilcoxon", tie_correct=a.tie_correct, pts=True, n_genes=ng, use_raw=False)
    if a.pair:
        kw.update(groups=[a.pair[0]], reference=a.pair[1])
    t0 = time.perf_counter()
    sc.tl.rank_genes_groups(adata, "cl", **kw)
    t = time.perf_counter() - t0
    parts = []
    for g in adata.uns["rank_genes_groups"]["names"].dtype.names:
        df = sc.get.rank_genes_groups_df(adata, group=g)
        pts = adata.uns["rank_genes_groups"]["pts"][g] if not a.pair else None
        df["cluster"] = g
        if pts is not None:
            df["pct1"] = pts.reindex(df["names"]).to_numpy()
            df["pct2"] = adata.uns["rank_genes_groups"]["pts_rest"][g].reindex(df["names"]).to_numpy()
        parts.append(df)
    pd.concat(parts).rename(columns={"names": "gene"}).to_csv(a.out, sep="\t", index=False)
    print(f"rank_genes_groups_s={t:.3f}", file=sys.stderr)


# --------------------------------------------------------------------------------------- the chain
def run_chain(h5: Path, work: Path, rust_bin: Path, threads: int, resolution: float) -> Path:
    from cellTools.workflow import Workflow
    from cellTools.workflow.commands import build

    out = work / "chain"
    store = out / "05_cluster.zarr"
    if store.is_dir():
        return store
    wf = Workflow()
    wf.settings.input, wf.settings.outdir, wf.settings.threads = str(h5), str(out), threads
    wf.qc.mt_prefix = "mt-"
    wf.cluster.resolution = resolution
    env = dict(os.environ, CELLTOOLS_BIN_DIR=str(rust_bin))
    env["PATH"] = os.path.dirname(sys.executable) + os.pathsep + env["PATH"]
    out.mkdir(parents=True, exist_ok=True)
    for st in build(wf):
        t0 = time.perf_counter()
        subprocess.run(["bash", "-c", st.shell()], env=env, check=True, capture_output=True)
        print(f"chain {st.phase}: {time.perf_counter() - t0:.1f} s", file=sys.stderr)
    return store


def dump(store: Path, dump_dir: Path, scale: int) -> tuple[int, int, int]:
    """X (log-normalised) as CSR binaries, labels as u16, gene names. ``scale`` repeats the cells."""
    import anndata as ad

    a = ad.read_zarr(store)
    a.var_names_make_unique()  # the store indexes genes by symbol, which repeat (Seurat appends -1, -2 too)
    x = a.X.tocsr().astype(np.float32)
    lab = a.obs["leiden"].astype(str)
    order = sorted(lab.unique(), key=int)
    codes = lab.map({c: i for i, c in enumerate(order)}).to_numpy().astype("<u2")
    if scale > 1:
        import scipy.sparse as sp
        x, codes = sp.vstack([x] * scale).tocsr(), np.tile(codes, scale)
    dump_dir.mkdir(parents=True, exist_ok=True)
    x.indptr.astype("<u8").tofile(dump_dir / "indptr.u64")
    x.indices.astype("<u4").tofile(dump_dir / "indices.u32")
    x.data.astype("<f4").tofile(dump_dir / "data.f32")
    codes.tofile(dump_dir / "labels.u16")
    (dump_dir / "genes.txt").write_text("\n".join(a.var_names) + "\n")
    (dump_dir / "meta.txt").write_text(f"{x.shape[0]} {x.shape[1]} {len(order)}\n")
    (dump_dir / "clusters.txt").write_text("\n".join(order) + "\n")
    return x.shape[0], x.shape[1], len(order)


def build_rust(work: Path) -> Path:
    proj = work / "proto"
    exe = proj / "target" / "release" / "markers_spike"
    (proj / "src").mkdir(parents=True, exist_ok=True)
    shutil.copy(HERE / "markers_spike.rs", proj / "src" / "main.rs")
    (proj / "Cargo.toml").write_text(
        '[package]\nname = "markers_spike"\nversion = "0.0.0"\nedition = "2021"\n'
        '[dependencies]\nrayon = "1"\nlibm = "0.2"\n[profile.release]\nopt-level = 3\n')
    subprocess.run(["cargo", "build", "--release", "--offline"], cwd=proj, check=True, capture_output=True)
    return exe


def timed(cmd: list[str], env: dict | None = None) -> tuple[float, float, str]:
    """Run under /usr/bin/time: (wall s, peak RSS MB, stderr of the command)."""
    r = subprocess.run(["/usr/bin/time", "-f", "TIME %e %M", *cmd], capture_output=True, text=True,
                       env=env, check=True)
    last = [ln for ln in r.stderr.splitlines() if ln.startswith("TIME ")][-1].split()
    return float(last[1]), float(last[2]) / 1024, r.stderr


# ---------------------------------------------------------------------------------------- compare
def rank_of(s: pd.Series) -> pd.Series:
    return s.rank(ascending=False, method="first")


def top_agreement(a: pd.DataFrame, b: pd.DataFrame, col_a: str, col_b: str) -> pd.DataFrame:
    """Per cluster: overlap of the top-TOP genes (by score, descending), Spearman of the ranks of the
    shared genes, and Spearman of the scores over all genes."""
    rows = []
    for cl in sorted(a["cluster"].unique(), key=int):
        x = a[a.cluster == cl].set_index("gene")[col_a]
        y = b[b.cluster == cl].set_index("gene")[col_b].reindex(x.index)
        ta, tb = set(x.nlargest(TOP).index), set(y.nlargest(TOP).index)
        both = sorted(ta & tb)
        rho_top = (rank_of(x[both]).corr(rank_of(y[both]), method="spearman") if len(both) > 2 else np.nan)
        rows.append({"cluster": cl, "overlap": len(ta & tb), "rho_top": rho_top,
                     "rho_all": x.corr(y, method="spearman")})
    return pd.DataFrame(rows)


def bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def md_table(df: pd.DataFrame, fmt: str = "{:.4g}") -> str:
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(fmt.format(v) if isinstance(v, float) else str(v) for v in r) + " |")
    return "\n".join(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("workdir", nargs="?")
    ap.add_argument("--rust-bin", help="dir with the cell*-rs release binaries (CELLTOOLS_BIN_DIR)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--resolution", type=float, default=0.4)
    ap.add_argument("--scale", type=int, default=1, help="repeat the cells N times (timing only)")
    ap.add_argument("--report")
    ap.add_argument("--child", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--dump", help=argparse.SUPPRESS)
    ap.add_argument("--out", help=argparse.SUPPRESS)
    ap.add_argument("--tie-correct", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--pair", nargs=2, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.child:
        return child_scanpy(a)

    repo = next(p for p in (HERE.parent.parent, Path.home() / "bioinfo/scdeeptools")
                if (p / H5_REL).is_file())
    work = Path(a.workdir).resolve()
    work.mkdir(parents=True, exist_ok=True)
    store = run_chain(repo / H5_REL, work, Path(a.rust_bin), a.threads, a.resolution)
    dump_dir = work / f"dump_x{a.scale}"
    n, g, k = dump(store, dump_dir, a.scale) if not (dump_dir / "meta.txt").exists() else \
        tuple(map(int, (dump_dir / "meta.txt").read_text().split()))
    clusters = (dump_dir / "clusters.txt").read_text().split()
    sizes = np.bincount(np.fromfile(dump_dir / "labels.u16", "<u2"), minlength=k)
    big = [clusters[i] for i in np.argsort(-sizes)[:2]]
    # the pair is two cluster ids, in the integer coding of labels.u16 for Rust and as names for scanpy
    pair_codes = [clusters.index(c) for c in big]
    exe = build_rust(work)
    lines = [f"cells {n}, genes {g}, clusters {k} at resolution {a.resolution}, cluster sizes "
             f"{dict(zip(clusters, sizes.tolist()))}, threads {a.threads}", ""]

    env1 = dict(os.environ, NUMBA_NUM_THREADS=str(a.threads), OMP_NUM_THREADS=str(a.threads))
    sc_env = dict(env1, NUMBA_CACHE_DIR=str(work / "numba"))
    this = [sys.executable, str(Path(__file__).resolve()), "--child", "--dump", str(dump_dir)]

    def cached(out: Path, run) -> tuple:
        """Timings next to the table: a rerun after an analysis fix does not repeat the slow runs."""
        meta = out.with_suffix(".json")
        if out.is_file() and meta.is_file():
            return json.loads(meta.read_text())
        res = run()
        meta.write_text(json.dumps(res))
        return res

    def run_scanpy(tag: str, extra: list[str], env: dict) -> tuple[pd.DataFrame, tuple]:
        out = work / f"scanpy_{tag}_x{a.scale}.tsv"

        def go():
            w, rss, err = timed([*this, "--out", str(out), *extra], env)
            return [w, rss, float([ln for ln in err.splitlines() if ln.startswith("rank_genes_groups_s=")][0]
                                  .split("=")[1])]
        t = cached(out, go)
        return pd.read_csv(out, sep="\t", dtype={"cluster": str}), tuple(t)

    def run_rust(tag: str, thr: int, extra: list[str]) -> tuple[pd.DataFrame, tuple]:
        out = work / f"rust_{tag}_x{a.scale}.tsv"

        def go():
            runs = []
            for _ in range(3):
                w, rss, err = timed([str(exe), str(dump_dir), str(out), str(thr), *extra])
                runs.append([w, rss, dict(kv.split("=") for kv in err.strip().splitlines()[0].split())])
            return min(runs, key=lambda r: r[0])
        t = cached(out, go)
        return pd.read_csv(out, sep="\t", dtype={"cluster": str, "gene": int}), tuple(t)

    genes = (dump_dir / "genes.txt").read_text().split("\n")[:g]
    sp_ovr, t_sp = run_scanpy("ovr", [], sc_env)
    sp_tc, t_sp_tc = run_scanpy("ovr_tc", ["--tie-correct"], sc_env)
    _, t_sp1 = run_scanpy("ovr_t1", [], dict(sc_env, NUMBA_NUM_THREADS="1", OMP_NUM_THREADS="1"))
    sp_pair, t_sp_pair = run_scanpy("pair", ["--pair", *big], sc_env)
    rs, t_rs = run_rust("ovr", a.threads, [])
    rs1, t_rs1 = run_rust("ovr_t1", 1, [])
    rs_pair, t_rs_pair = run_rust("pair", a.threads, ["--pair", str(pair_codes[0]), str(pair_codes[1])])
    for df in (rs, rs1, rs_pair):
        df["cluster"] = df["cluster"].map(lambda i: clusters[int(i)])
        df["gene"] = df["gene"].map(lambda i: genes[int(i)])

    def rust_inner(t):
        return " / ".join(f"{float(t[2][k]):.2f}" for k in ("load_s", "csc_s", "compute_s", "write_s"))

    lines += ["## Runtime and peak memory (wall s, peak RSS MB; includes process start and data load)", "",
              f"Load average of the host while this ran: {os.getloadavg()[0]:.0f} on {os.cpu_count()} cores. "
              "scanpy: one run (inner s = rank_genes_groups only, on a loaded matrix); Rust: best of 3, inner s = "
              "load / CSR to CSC / compute / TSV write.", "",
              md_table(pd.DataFrame([
                  ["scanpy wilcoxon one-vs-rest", a.threads, t_sp[0], t_sp[1], f"{t_sp[2]:.2f}"],
                  ["scanpy wilcoxon one-vs-rest, tie_correct", a.threads, t_sp_tc[0], t_sp_tc[1], f"{t_sp_tc[2]:.2f}"],
                  ["scanpy wilcoxon one-vs-rest", 1, t_sp1[0], t_sp1[1], f"{t_sp1[2]:.2f}"],
                  [f"scanpy wilcoxon {big[0]} vs {big[1]}", a.threads, t_sp_pair[0], t_sp_pair[1], f"{t_sp_pair[2]:.2f}"],
                  ["Rust prototype one-vs-rest", a.threads, t_rs[0], t_rs[1], rust_inner(t_rs)],
                  ["Rust prototype one-vs-rest", 1, t_rs1[0], t_rs1[1], rust_inner(t_rs1)],
                  [f"Rust prototype {big[0]} vs {big[1]}", a.threads, t_rs_pair[0], t_rs_pair[1], rust_inner(t_rs_pair)],
              ], columns=["run", "threads", "wall s", "peak RSS MB", "inner s"]), "{:.2f}"), ""]

    # --- agreement
    def merged(sp: pd.DataFrame) -> pd.DataFrame:
        return sp.merge(rs, on=["cluster", "gene"], suffixes=("_sc", "_rs"))
    m = merged(sp_ovr)
    ag1 = top_agreement(rs, sp_ovr, "z_scanpy", "scores")
    ag2 = top_agreement(rs, sp_tc, "z_r", "scores")
    ag3 = top_agreement(rs, sp_ovr, "z_r", "scores")
    summ = pd.DataFrame([
        ["Rust z (scanpy formula) vs scanpy default", ag1.overlap.mean(), ag1.overlap.min(), ag1.rho_top.mean(), ag1.rho_all.min()],
        ["Rust z (ties + continuity, R) vs scanpy tie_correct", ag2.overlap.mean(), ag2.overlap.min(), ag2.rho_top.mean(), ag2.rho_all.min()],
        ["Rust z (ties + continuity, R) vs scanpy default", ag3.overlap.mean(), ag3.overlap.min(), ag3.rho_top.mean(), ag3.rho_all.min()],
    ], columns=["comparison", f"mean top-{TOP} overlap", "min overlap", "mean rho (shared genes)", "min rho (all genes)"])
    lines += [f"## Agreement of the top {TOP} genes per cluster (ranked by score, positive side)", "",
              md_table(summ, "{:.4g}"), "", "Per cluster, Rust (scanpy formula) vs scanpy default:", "",
              md_table(ag1, "{:.4f}"), ""]
    lines += ["## Numerical agreement over all (cluster, gene) pairs", "",
              f"- |z_rust - z_scanpy| max {np.abs(m.z_scanpy - m.scores).max():.2e}; "
              f"p-value max relative difference {(np.abs(m.p_scanpy - m.pvals) / np.maximum(m.pvals, 1e-300)).max():.2e} "
              f"(over p > 1e-300)",
              f"- Seurat-style log2FC (mean of expm1, then log2(mean+1)) vs scanpy log2FC: Spearman "
              f"{m.lfc_seurat.corr(m.logfoldchanges, method='spearman'):.4f}, median |diff| "
              f"{np.abs(m.lfc_seurat - m.logfoldchanges).median():.3f}, scanpy-formula in Rust vs scanpy max |diff| "
              f"{np.abs(m.lfc_scanpy - m.logfoldchanges).max():.2e}",
              f"- pct detected, Rust vs scanpy pts: max |diff| "
              f"{max(np.abs(m.pct1_rs - m.pct1_sc).max(), np.abs(m.pct2_rs - m.pct2_sc).max()):.2e}", ""]

    # --- exact tie-corrected test on a sample
    import scipy.sparse as sp
    from scipy.stats import mannwhitneyu, norm
    x = sp.csr_matrix((np.fromfile(dump_dir / "data.f32", "<f4"), np.fromfile(dump_dir / "indices.u32", "<u4"),
                       np.fromfile(dump_dir / "indptr.u64", "<u8")), shape=(n, g)).tocsc()
    lab = np.fromfile(dump_dir / "labels.u16", "<u2")
    gidx = {name: i for i, name in enumerate(genes)}
    sample = rs.sample(300, random_state=0)
    dz = []
    for _, r in sample.iterrows():
        col = x[:, gidx[r.gene]].toarray().ravel()
        inn = lab == clusters.index(r.cluster)
        res = mannwhitneyu(col[inn], col[~inn], use_continuity=True, method="asymptotic")
        dz.append((res.pvalue, r.p_r))
    dz = np.array(dz)
    ok = (dz[:, 0] > 1e-250) & (dz[:, 1] > 1e-250)
    zdiff = np.abs(norm.isf(dz[ok, 0] / 2) - norm.isf(dz[ok, 1] / 2))
    lines += ["## Tie handling", "",
              f"- scipy `mannwhitneyu(use_continuity=True, method='asymptotic')` (tie-corrected variance) vs Rust "
              f"z_r, 300 random (cluster, gene) pairs ({int(ok.sum())} with p > 1e-250): max |z| difference "
              f"{zdiff.max():.2e}",
              f"- share of the zero block: mean fraction of cells with a zero per gene "
              f"{1 - np.diff(x.indptr).mean() / n:.3f}",
              f"- z with ties+continuity vs scanpy z: median |z_r| / |z_scanpy| = "
              f"{(m.z_r.abs() / m.scores.abs().replace(0, np.nan)).median():.3f}, "
              f"5th and 95th percentile {(m.z_r.abs() / m.scores.abs().replace(0, np.nan)).quantile(.05):.3f} and "
              f"{(m.z_r.abs() / m.scores.abs().replace(0, np.nan)).quantile(.95):.3f}", ""]

    # --- normal approximation and correction
    nmin = int(rs.n1.min())
    lines += ["## Normal approximation and p-value correction", "",
              f"- smallest group {nmin} cells (rest {n - nmin}). Ties (about 87% of the values of a gene are the "
              f"same zero) rule out exact p-values, so the normal approximation is the only option; with a group "
              f"of {nmin} cells it is rough, and p-values of such a cluster are best read as a ranking",
              f"- p underflow (p = 0 in double precision, |z| > 38.5): scanpy formula "
              f"{(rs.p_scanpy == 0).sum()}, tie-corrected {(rs.p_r == 0).sum()} of {len(rs)} (cluster, gene) pairs; "
              f"ranking by z, not by p, keeps their order",
              "- genes passing, per cluster. BH: Benjamini-Hochberg over all genes of the cluster (scanpy default). "
              "Bonferroni: p times the number of genes of the object (Seurat). Seurat set: the tie-corrected "
              "Bonferroni p < 0.05, max(pct1, pct2) >= 0.05 (min.pct), avg_log2FC > 0.25 (logfc.threshold, "
              "only.pos), Seurat log2FC"]
    sig = []
    for cl, d in rs.groupby("cluster"):
        pb = np.minimum(d.p_r.to_numpy() * g, 1)
        keep = (np.maximum(d.pct1, d.pct2) >= 0.05) & (d.lfc_seurat > 0.25)
        sig.append([cl, int((bh(d.p_scanpy.to_numpy()) < .05).sum()), int((bh(d.p_r.to_numpy()) < .05).sum()),
                    int((pb < .05).sum()), int(((pb < .05) & keep).sum())])
    lines += ["", md_table(pd.DataFrame(sig, columns=[
        "cluster", "BH q<0.05 (scanpy z)", "BH q<0.05 (tie-corrected z)", "Bonferroni p<0.05 (tie-corrected z)",
        "Seurat set"])), ""]

    # --- pair
    chk = top_agreement(rs_pair[rs_pair.cluster == big[0]], sp_pair, "z_scanpy", "scores")
    both = rs_pair[rs_pair.cluster == big[0]].merge(sp_pair, on=["gene"], suffixes=("_rs", "_sc"))
    lines += [f"## Contrast {big[0]} vs {big[1]} (only those two cells sets)", "",
              f"- top-{TOP} overlap with scanpy (groups=[{big[0]}], reference={big[1]}): "
              f"{int(chk.overlap.iloc[0])}, rho {chk.rho_top.iloc[0]:.4f}; max |z diff| "
              f"{np.abs(both.z_scanpy - both.scores).max():.2e}", ""]
    text = "\n".join(lines)
    print(text)
    if a.report:
        Path(a.report).write_text(text + "\n")


if __name__ == "__main__":
    main()
