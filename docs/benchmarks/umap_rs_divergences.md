# umap-rs vs umap-learn: divergences that matter for cellTools

Source of the claims: upstream `DIVERGENCES.md` (umap-rs `main`, last commit 2025-12-02, crate 0.4.5, the only crates.io release that matters) **checked against the code** of
`umap-rs/src` (read in full) and against measurements (`umap_rs_eval.md`). Where `DIVERGENCES.md` and the code disagree, the code and the measurement win, and the row says so.

Our case: input is a 50-D PCA embedding or the exact kNN graph `cellNeighbors` wrote (`obsp/*_distances`, k=15 non-self, scanpy order: self first at distance 0, then neighbours
ascending, 16 columns). umap-rs takes the kNN as arrays, so the kNN step is identical for both tools by construction; only the layout step (fuzzy graph, init, SGD) differs.

## Verdict per divergence

| # | Topic | umap-learn 0.5.12 | umap-rs 0.4.5 | What upstream `DIVERGENCES.md` says | Matters here? |
|---|---|---|---|---|---|
| 1 | **SGD attraction/repulsion kernel** (Euclidean fast path, the default) | denominator `1 + a*d^(2b)` (`a*pow(dist_sq, b) + 1`) | denominator `1 + a*d^(2b)*d^2` in all four places (`a * dist_pow_b * dist_squared + 1.0`). The generic-metric path has the right kernel | "SGD update rules are mathematically identical" | **Yes, fatal.** Output is structureless; see `umap_rs_eval.md`. Open upstream issue #8, open PR #6 (unmerged) fixes it. Patch: `umap_rs_kernel.patch` |
| 2 | **Head/tail embedding in the optimiser** | one array is both head and tail (`optimize_layout_euclidean(emb, emb, ...)`), updates are seen immediately | `Optimizer::step_epochs` clones the embedding once per call and passes the clone as the tail; tail reads are stale for the whole call (`Umap::fit` makes one call for all 200-500 epochs) and the `move_other` updates go to the clone, which is dropped | "Lock-free parallel SGD matches Python" | **Yes, fatal** together with #1. Also fixed by PR #6. Patch: `umap_rs_alias_tail.patch` |
| 3 | **Curve parameters a, b** (from `min_dist`, `spread`) | `scipy.optimize.curve_fit` | hand-written 1000-step gradient descent (lr 0.01) that does not converge: for min_dist 0.4 it returns a=1.30, b=0.98 (scipy: 0.77, 1.22), for 0.8 a=0.93, b=0.90 (scipy 0.23, 1.68); only min_dist 0.1 is close (1.52/0.90 vs 1.58/0.90) | not mentioned | **Yes for martzloff's min_dist=0.4**: with umap-rs's own a,b the layout barely reacts to `min_dist`. Workaround, no patch: compute a, b in Python and pass `ManifoldParams{a, b}` |
| 4 | **Initialisation** | spectral (default) or random/PCA/array; spectral init is scaled isotropically to +-10 and gets 1e-4 noise | **none built in** (caller must pass an `n x 2` array); the optimiser min-max rescales *each axis separately* to [0, 10], no noise | "Spectral initialization uses same eigensolver" (false: there is no spectral init in the crate; the README says "You must provide your own initialization") | **Yes.** We would have to compute the spectral layout ourselves (cellSpectral-style eigensolver in Rust, or umap-learn's) or accept PCA/random init. The anisotropic rescale is a small distortion of a PCA/spectral start |
| 5 | **Seeds and determinism** | `random_state=int` => single-threaded SGD, bit-reproducible; `None` => parallel | no seed at all: negative samples come from `rand::rng()` (OS-seeded thread RNG, created per edge per epoch), SGD is always parallel with data races | "Different RNG ... not bit-identical" | **Yes for reproducibility.** The same input and init give a different layout every run (Procrustes between repeats is in the notebooks). A QC UI that wants "Run twice, same picture" cannot get it from umap-rs; the layout is only reproducible if the optimiser is patched to take a seed and run serial |
| 6 | Parallel graph construction, direct CSR, u32 indices | sequential numba | rayon | "Results are identical" | **No.** Checked: edge count identical and total weight within 1.5e-5 (f32 summation order) on pbmc3k, brain10k, BMMC subset, at k=16/min_dist 0.1 and k=12/min_dist 0.4. Self-loops in column 0 are skipped by both, so the scanpy-order graph needs no adaptation. Faster, same graph |
| 7 | Epoch rule, learning-rate schedule, negative sample rate, edge-weight threshold `max/n_epochs`, default epochs (500 if n <= 10000 else 200) | as stated | same | "match exactly" | **No** (checked in code). `n_epochs` None gives 200 epochs for our 10k-20k sets in both |
| 8 | Metrics | many, incl. sparse, precomputed | Euclidean fast path, generic via a trait (slower path) | "Euclidean + generic via trait only" | **No.** We only need Euclidean |
| 9 | Input | sparse or dense, computes kNN itself (pynndescent) | dense only; kNN must be supplied; `data` is only used for `n_samples` (but is still required as a dense f32 array); `knn_dists.shape[1]` must equal `n_neighbors` exactly (slice the columns) | "Dense arrays only" | **Minor.** We have the exact kNN already. Memory: a dense f32 PCA copy is allocated for nothing |
| 10 | Missing features | `transform`, supervised/semi-supervised, DensMAP, input validation | none of these (`transform` is `todo!()`), little validation (panics on bad shapes) | "Removed features" | **No** for a one-shot 2-D layout. Would matter if the UI wanted to project new cells onto an existing layout |
| 11 | Disconnected vertices | rows with an all-zero graph row get a NaN embedding | same (set to NaN after the fit) | not mentioned | **No** (not a divergence). Neither handles cells with a NaN embedding row in the store (cellNeighbors leaves their graph rows empty): slice them out before the layout |
| 12 | Floating point | numba, mixed f32/f64 | f32 throughout, fused set-operation arithmetic | "minor numerical differences" | No visible effect: graph weights agree to 1.5e-5 (row 6) |
| 13 | Maintenance | active | one maintainer, no commits since 2025-12-02, PR #6 and issue #8 open | not mentioned | **Yes for a long-term dependency.** We would carry patches ourselves. Rechecked 2026-12-14: still dormant, not archived (last commit 2025-12-02, crates.io newest 0.4.5, no releases); PR #6 has had no review or maintainer reply since 2026-05-01. Details in `umap_rs_eval.md`, "Upstream status and PR #6" |
| 14 | Upstream status of the fixes (2026-12-14) | n/a | fixes exist as open PR #6 (EricMarcus-ai:math_fix, +81/-12) and are confirmed by a user in issues #7 and #8; forks: keanemind (seed), chschytzmcy (kernel fix, global init rescale; stale tail clone not fixed). No a/b fix, no spectral init upstream or in forks | not mentioned | **Pointer:** rows 1 and 2 are fixed by PR #6 (measured equal to our patches, `umap_rs_eval.md`); rows 3 and 4 are not fixed anywhere; row 5 only in keanemind's fork, which forces serial SGD (6-8x slower) |

## What this means for the two inputs

- **kNN graph from cellNeighbors (our case):** works as input, with the self-first scanpy order, after slicing to the wanted number of columns. The fuzzy graph it builds equals umap-learn's (row 6).
- **PCA embedding:** only used for the dense `data` argument and, optionally, as init; umap-rs never computes a kNN from it.

## Not verified

- Behaviour above 70k cells, with `symmetrize=false`, `n_components != 2`, or with the generic metric path: not run.
- Upstream's performance claims (264 M cells in 2 h on 126 cores): not run.
- `manifolds-rs` (mentioned in upstream issue #8 as a Rust UMAP that gives correct output): not evaluated here.
