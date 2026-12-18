# UMAP start-up in cellStudio: warm worker or the umapx engine?

**Decision: the Rust engine (`umapx`). Do not build a warm umap-learn worker.** A fresh `umapx` process draws a
layout in 4-7 s, including reading the graph and writing the store. A fresh umap-learn process needs 34-40 s
(21-26 s with `precomputed_knn`). A warm umap-learn worker, which pays import and compilation once, still needs
7-12 s per Run after the first, which is slower than a cold `umapx`, and it adds a long-lived process to
manage. The layouts of the two engines are as alike as two umap-learn seeds are. The default of `umap.engine`
stays `umap-learn` for now: `umapx` is a private repo and CI does not test it (Vikunja #59).

All timings were taken on deep19 while it was shared (1-minute load average 5-19 on 128 CPUs at launch of each
run, column `load1` in the tsv), so absolute seconds are noisy. The gap is 5-8x and does not depend on the load.

## What was run

- Datasets, graph and parameters as in `umap_precomputed_knn.md`: **martzloff** (6,980 cells, real cellStudio
  chain), **brain10k** (10,043 cells), **bmmc** (19,999 cells). `n_neighbors` 15, `min_dist` 0.5, spread 1,
  euclidean, all 50 PCs, threads 4 (studio defaults). Stores built in `$TMPDIR` by `umap_precomputed_knn.py prep`.
- Layouts come from the production functions of `cellTools.ui.umap`:
  `plain` (umap-learn, its own neighbour search), `pre` (umap-learn on the cellNeighbors graph), `ux` (umapx
  deterministic mode, seeds 0-4), `uxp` (umapx parallel mode, 5 runs). umapx always lays out the cellNeighbors
  graph, so `pre` is its like-for-like umap-learn row. Metrics are those of `umap_precomputed_knn.md`.
- Timings: the CLI of the phase (`python -m cellTools.ui.umap`), which is what the cellStudio job runner starts, in
  a fresh process, one at a time: 1 run with an empty `NUMBA_CACHE_DIR` (cold), then 3 with the numba cache
  warm. Warm worker: one umap-learn process fitting the same layout three times, which is what a long-lived worker
  would do for each Run after the first.
- `umapx` binary built from `../umapx` (main, `c1e5e81`), umap-learn as locked in `uv.lock`.

## Start-up (seconds, mean of the repeats)

Wall time of one Run in a fresh process (the in-tool time, which excludes interpreter start-up, is 1 s lower):

| dataset | umap-learn cold cache | umap-learn | umap-learn + `precomputed_knn` | umapx |
|---|---|---|---|---|
| martzloff | 45.4 | 36.4 | 23.2 | 5.6 |
| brain10k | 39.4 | 34.5 | 21.7 | 4.2 |
| bmmc | 45.3 | 40.0 | 26.1 | 6.2 |

umapx does not depend on the numba cache (cold 5.5 / 4.0 / 7.0 s, in the same range as warm).

A warm umap-learn worker (fit time inside the process; the import, 7.5 s, is paid once):

| dataset | variant | fit 1st | fit 2nd | fit 3rd |
|---|---|---|---|---|
| martzloff | plain | 29.6 | 10.0 | 9.6 |
| martzloff | pre | 13.4 | 9.8 | 9.2 |
| brain10k | plain | 24.7 | 6.9 | 7.0 |
| brain10k | pre | 11.7 | 7.5 | 6.4 |
| bmmc | plain | 29.2 | 11.8 | 11.7 |
| bmmc | pre | 18.6 | 12.1 | 10.9 |

The 7-12 s of a warm fit is the layout itself (umap-learn's SGD with a seed is single-threaded), so no
warm-up removes it. umapx lays out the same graph in 4-7 s in a fresh process. A worker only helps the second
and later Runs, so the first Run of each session stays at 37-45 s.

## Layout parity (umapx against umap-learn)

15-NN overlap of the 2-D layouts, mean (min-max); "seed baseline" is the overlap of two layouts of the same
engine that differ only by seed:

| pair | martzloff | brain10k | bmmc |
|---|---|---|---|
| plain vs plain (seed baseline) | 0.524 (0.486-0.544) | 0.375 (0.341-0.410) | 0.445 (0.425-0.455) |
| pre vs pre (seed baseline) | 0.573 (0.502-0.606) | 0.369 (0.343-0.383) | 0.399 (0.390-0.408) |
| ux vs ux (seed baseline) | 0.522 (0.475-0.560) | 0.373 (0.349-0.390) | 0.431 (0.417-0.458) |
| plain vs ux | 0.518 (0.490-0.544) | 0.374 (0.345-0.405) | 0.429 (0.408-0.447) |
| pre vs ux | 0.535 (0.505-0.578) | 0.378 (0.344-0.413) | 0.385 (0.368-0.397) |

umapx against umap-learn overlaps as much as two umap-learn seeds do. Quality of single layouts (mean over
5 seeds; full tables with ranges in `umap_engine_cold_start.tsv`, `report` prints them):

| dataset | engine | trustworthiness | silhouette (Leiden) | 15-NN purity (Leiden) |
|---|---|---|---|---|
| martzloff | plain / pre / ux | 0.954 / 0.954 / 0.953 | 0.359 / 0.360 / 0.357 | 0.912 / 0.909 / 0.908 |
| brain10k | plain / pre / ux | 0.928 / 0.927 / 0.928 | 0.267 / 0.283 / 0.273 | 0.899 / 0.904 / 0.897 |
| bmmc | plain / pre / ux | 0.975 / 0.974 / 0.974 | 0.334 / 0.327 / 0.321 | 0.922 / 0.920 / 0.917 |

Trustworthiness and the share of PCA neighbours kept in 2-D (`overlap_with_pca_knn`) agree to 2-3 decimals.
umapx's bmmc silhouette (0.321, range 0.300-0.332) is the lowest of the three engines but its range overlaps
the range of `pre` (0.317-0.339). The label purity on the Azimuth annotation is the same on brain10k and bmmc
(0.834 / 0.778 against 0.834 / 0.779).

Procrustes disparity (global arrangement of the clusters) varies a lot with the seed in every engine and does
not rank them. One case to know: on martzloff two umapx seeds give a disparity of 0.67 (0.62-0.71), larger than any umap-learn pair
(plain 0.21, range 0.04-0.40). The 15-NN overlap of these layouts is normal (0.52), so the local structure is
as usual and the clusters sit in another arrangement. The parallel mode (`uxp`) repeats more closely between
runs (overlap 0.65-0.73) than the deterministic seeds of umapx do.

## Reproduce

```
cargo build --release --manifest-path rust/Cargo.toml                  # cellRNA-rs, cellNeighbors-rs, cellCluster-rs, ...
cargo build --release --manifest-path ../umapx/Cargo.toml              # same CARGO_TARGET_DIR: umapx lands next to them
python docs/benchmarks/umap_precomputed_knn.py prep --work W --bin-dir DIR   # stores (needs the ui extra)
python docs/benchmarks/umap_engine_cold_start.py layouts --work W --bin-dir DIR
python docs/benchmarks/umap_engine_cold_start.py time    --work W --bin-dir DIR
python docs/benchmarks/umap_engine_cold_start.py report  --work W
```

`--work` and `--bin-dir` default to `$TMPDIR/umapengine` and `$TMPDIR/cargo-target-analysis-umap-engine/release`.
The stores and layouts in W were deleted after the run.
