# umap-rs as the UMAP layout step: evaluation

Evaluation only. Nothing is wired into any `cell*` command. umap-rs 0.4.5 (crates.io, same as `main`, last commit 2025-12-02) against umap-learn 0.5.12.
Numbers: `umap_rs_eval.tsv` (long format, produced by `umap_rs_eval_collect.py` from the notebooks). Divergence-by-divergence table: `umap_rs_divergences.md`.

## Recommendation: keep umap-learn for the QC UI now; if speed or the Python dependency becomes a problem, port the layout into cellTools Rust. Do not depend on umap-rs 0.4.5

1. **umap-rs 0.4.5 does not compute a UMAP.** On every dataset its layout is structureless (trustworthiness 0.65-0.69 against 0.88-0.99 for umap-learn, silhouette of labels/clusters negative, 15-NN preservation 0.04 against 0.14-0.23). Two bugs in the Euclidean optimiser (below). Upstream has an open issue (#8) and an open, unmerged PR (#6) that fixes exactly these two; the repo has had no commit since 2025-12-02.
2. **With both fixes applied locally it matches umap-learn** on every quality metric (below), at 1.5-2x lower layout time at 16 threads on 10k-69k cells (slower on 2.7k). But the result is "umap-rs + our two patches + our own a,b + a spectral init we must supply + no seed", i.e. a fork we maintain.
3. The part worth having is small (graph + SGD, ~600 lines in the crate, graph construction verified identical to umap-learn), and cellTools already has the pieces it lacks (exact kNN, spectral eigensolver in `cellSpectral`, seeded RNG conventions). A port into `rust/` with a seed, serial deterministic mode and spectral init is a better foundation than a patched dependency. Not done here.

## What was run

- Inputs (`umap_rs_eval_prep.py`, datasets read in place, derived stores in `$TMPDIR/umaprs/stores`): brain10k RNA (10,043 cells, Azimuth `coarse_cell_type`, 21 labels), BMMC RNA subset (19,999 cells, `cell_type`, 22 labels), PBMC 3k (2,698 cells, no labels, Leiden only), plus all 69,243 BMMC cells for timing only. cellRNA `--n-hvg 2000 --n-pcs 50`, exact kNN `cellNeighbors -k 15` (16 columns, scanpy order; sliced to the first *n* columns of a 50-column graph for n_neighbors 30/50). Note: these graphs use all 50 PCs; the `like_for_like` graphs use 30.
- Both tools get the **same kNN arrays** (umap-learn via `precomputed_knn`), so only the layout step differs. umap-rs through `rust/umaprs-eval` (`umaprs-layout`, reads `obsp/ct15_distances` and `obsm/X_pca` from the zarr store read only; built into `$TMPDIR/cargo-target-umaprs*`).
- Notebooks (executed, outputs stored): `umap_rs_eval_brain10k.ipynb`, `umap_rs_eval_bmmc.ipynb`, `umap_rs_eval_pbmc3k.ipynb`, `umap_rs_eval_timing.ipynb`. Regenerate with `make_umap_rs_eval_notebooks.py`.
- Variants of umap-rs: **as published**; `umap_rs_alias_tail.patch` (patch 1); `umap_rs_kernel.patch` (patch 2); both. Both patches are equivalent in effect to upstream PR #6 (found independently from the source, then confirmed against the PR).

## Findings

**1. Two optimiser bugs (ablation, same init and graph for all rows; brain10k shown, the others are alike):**

| variant | trust | 15-NN pres. | sil. Leiden | 15-NN overlap with umap-learn |
|---|---|---|---|---|
| umap-learn (seed 0) | 0.931 | 0.217 | 0.321 | 1 |
| umap-rs as published (`fit`) | 0.654 | 0.039 | -0.290 | 0.04 |
| + tail aliased only | 0.644 | 0.088 | -0.298 | 0.06 |
| + kernel fixed only | 0.931 | 0.209 | 0.344 | 0.36 |
| + both | 0.932 | 0.222 | 0.322 | 0.39 |

- Kernel: the Euclidean fast path divides by `1 + a*d^(2b)*d^2` instead of `1 + a*d^(2b)` (four places). The generic path is correct.
- Tail: `Optimizer::step_epochs` clones the embedding once per call and uses the clone as the tail array. `Umap::fit` calls it once for all 200-500 epochs, so every attraction/repulsion sees the *initial* positions of the other end, and the tail's own updates are thrown away. Calling `step_epochs(1)` in a loop does not fix it (row "step_epochs(1)" in the notebooks).
- `DIVERGENCES.md` claims identical SGD rules and a spectral init; both are wrong (no init exists in the crate, the update rule differs).

**2. After the patches umap-rs and umap-learn agree as much as umap-learn agrees with itself.** Metrics (trust, 15-NN preservation, silhouettes, label purity) are within noise of umap-learn on all three sets. 15-NN overlap between the two tools is 0.38-0.50 (umap-learn vs umap-learn across seeds: 0.37-0.40 on brain10k/pbmc3k). Procrustes disparity between tools 0.03 (BMMC) to 0.14 (brain10k), versus 0.15 for umap-learn across seeds (brain10k, spectral init). With a random init all UMAPs differ a lot more across seeds (Procrustes 0.3-0.8), for both tools equally.

**3. Curve parameters a, b are wrong in umap-rs for min_dist >= 0.4** (own gradient descent vs scipy `curve_fit`): min_dist 0.4 gives a=1.30, b=0.98 (umap-learn 0.77, 1.22); 0.8 gives 0.93, 0.90 (0.23, 1.68). Without explicit a,b the layout barely reacts to min_dist, which matters for martzloff's n_neighbors=12, min_dist=0.4. Workaround without patching: pass scipy's a,b via `ManifoldParams` (sweeps have both). At min_dist 0.1 the difference is negligible.

**4. No seed, no init.** umap-rs's SGD always runs parallel and draws from an OS-seeded RNG: the same input and init give a different layout on each run (same-init repeats: Procrustes 0.14-0.16 on brain10k/pbmc3k). umap-learn with `random_state` is bit-reproducible (checked: Procrustes 0 on a rerun) but single-threaded. The "seed" of umap-rs in the notebooks only selects the initial layout. umap-rs has no spectral init, so a spectral start has to come from elsewhere (umap-learn here).

**5. Graph construction is identical** (edge counts equal, total weight within 1.5e-5, all three sets, k=16/min_dist 0.1 and k=12/min_dist 0.4), including the self-first scanpy order. It is also faster, but it is under 0.2 s up to 69k cells and does not matter.

**6. Time and memory** (median of 3, 1 for 69k; layout step only, kNN given; machine is a shared 128-core node):

| cells | tool | -p 4 | -p 16 | peak RSS |
|---|---|---|---|---|
| 10k | umap-learn, random init | 2.9 s | 1.0 s | 385 MB |
| 10k | umap-rs patched, random init | 1.8 s | 0.5 s | 248 MB |
| 20k | umap-learn, random init | 4.7 s | 1.6 s | 400 MB |
| 20k | umap-rs patched, random init | 3.6 s | 0.8 s | 283 MB |
| 69k | umap-learn, random init | 16.4 s | 5.3 s | 501 MB |
| 69k | umap-rs patched, random init | 11.9 s | 3.4 s | 424 MB |
| 69k | umap-learn, spectral init (default) | 23.1 s | 12.5 s | 659-684 MB |
| 69k | umap-learn seeded (1 thread) | 45 s | | 662 MB |

  - The speed advantage is 1.5-2x at 16 threads, not an order of magnitude; at 4 threads it is 1.3-1.6x. It shrinks further if the spectral init is counted: umap-learn needs 0.8 s (10k) to 9 s (69k) for graph + spectral init, which umap-rs leaves to the caller.
  - **The dominant cost for a UI is the Python process, not the layout:** a fresh umap-learn process spends ~8 s importing and ~6 s on numba JIT before the first fit (wall time 16-25 s for a 1-5 s layout). A long-lived worker pays this once; a process per Run pays it every time. umap-rs starts in milliseconds. If the UI runs a fresh process per Run, that, not SGD speed, is the argument for Rust.
  - umap-rs as published is as fast as the patched one, so its speed numbers are not a defence of its output.

## Caveats

- Quality was measured against the PCA space and labels, not against a human reading of the plots; silhouette of labels in 2-D is noisy across settings (brain10k sweep values jump between 0.0 and 0.25) and mostly reflects the PCA space (50-D reference 0.21 brain10k, 0.09 BMMC). Trustworthiness, 15-NN preservation and label purity are the stable ones. Pictures cannot show neighbourhood correctness, and island distances/sizes mean nothing in any UMAP.
- One PCA recipe, one kNN construction, Euclidean only, 2-D only, 2.7k to 69k cells. Not run: >70k cells, `symmetrize=false`, other metrics, `transform`, the upstream claim of 264 M cells.
- umap-learn's numbers use `precomputed_knn`, `low_memory=False`; threads via `NUMBA_NUM_THREADS`. Seeded umap-learn runs are single-threaded by design.
- cellTools binaries (cellQC-rna, cellRNA, cellNeighbors, cellCluster) came from an existing build in `$TMPDIR/cargo-target-ci` (2026-12-11 13:32), not rebuilt for this branch (HEAD 308b4e3); umap-rs was built with rustc 1.100.1.
- Timing is on a shared node: other users' load was not controlled; repeats vary by roughly 10-20%.
- `manifolds-rs` (cited in upstream issue #8 as correct) was not evaluated.

## Files

`rust/umaprs-eval/` (crate), `umap_rs_eval_prep.py`, `umaplearn_layout.py`, `umap_rs_eval_lib.py`, `make_umap_rs_eval_notebooks.py`, `umap_rs_eval_collect.py`, `umap_rs_alias_tail.patch`, `umap_rs_kernel.patch`, `umap_rs_divergences.md`, the four notebooks and `umap_rs_eval.tsv`.
To reproduce: build (`CARGO_TARGET_DIR=$TMPDIR/cargo-target-umaprs cargo build --release --manifest-path rust/umaprs-eval/Cargo.toml`; patched builds add `--config "patch.crates-io.umap-rs.path='<patched umap-rs>'"` into `cargo-target-umaprs-{p1,p2,p12}`), run the prep script, execute the notebooks with nbconvert, then the collector.
