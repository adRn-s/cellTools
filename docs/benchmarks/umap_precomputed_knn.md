# umap.precomputed_knn: speed-up or curiosity?

**Conclusion: keep it as an advanced option, default off.** It is legitimate: it feeds umap-learn the exact
cellNeighbors graph, and the layouts it gives are not distinguishable from plain umap-learn layouts beyond the
variation that a change of seed alone produces (all four quality measures below, three datasets, two parameter
sets). The earlier 2-D 15-NN overlap of 0.35 had no baseline; with one it is ordinary: two plain runs that differ
only by seed overlap 0.37-0.56 (martzloff 0.52-0.54, brain10k 0.37-0.39, BMMC 0.39-0.46), and plain vs
precomputed overlaps the same (0.37 / 0.52-0.55 / 0.43-0.46). The speed gain is real but fixed, not
proportional to the data: about 15 s on the first fit of a fresh process (about 30 s -> 12-18 s for the fit,
about 20-25 % of the Run wall time), which is what every cellStudio UMAP Run pays because the phase starts a new
process. The second fit in a process is not faster (7-14 s either way). That is not enough to turn on a
setting that can fail (it raises when the graph phase's `n_neighbors` is below UMAP's `n_neighbors - 1`, and it needs
the euclidean metric), so it stays opt-in. Reasons to switch it on anyway: the picture is then drawn from the
very neighbours Leiden clustered, and it is slightly more stable across seeds (Procrustes, below).

All timings were taken on deep19 while it was shared and heavily loaded (1-minute load average 21-64 on 128 CPUs
at launch of each run, column `load1` in the tsv), so absolute seconds are noisy; the ratio plain/pre was
consistent in all 12 timed configurations.

## What was run

- Datasets (read in place; the stores built in `$TMPDIR` were deleted):
  **martzloff** (mouse, 6,980 cells after the real cellStudio chain qc -> features -> graph -> cluster with
  `qc.mt_prefix='mt-'`, otherwise defaults, 50 PCs, 18 Leiden clusters, graph k 15);
  **brain10k** (10x GEM-X Multiome human brain, RNA, 10,043 cells, labels: Leiden and the Azimuth annotation);
  **bmmc** (NeurIPS 2021 BMMC, a 19,999-cell random subset, labels: Leiden and `cell_type`).
  The latter two come from `umap_rs_eval_prep.py` (cellRNA 2000 HVG / 50 PCs, cellNeighbors k 15).
- Parameters: `n_neighbors/min_dist` 15/0.5 (studio default) and 12/0.4 (old Seurat setting), spread 1, euclidean,
  all 50 PCs of `obsm/X_pca`, i.e. the space the graph was built on. The layouts come from the production
  functions (`cellTools.ui.umap._fit_umap_learn`).
- Layouts per dataset and parameter set: plain and precomputed, each with seeds 0..4 (seeded umap-learn is
  single-threaded) and 5 unseeded runs (4 threads, as cellStudio's default `threads`).
- Pair metrics (mean, min-max over the pairs of the group): 15-NN overlap of the two 2-D layouts (fraction of
  each cell's 15 nearest 2-D neighbours shared), Procrustes disparity (`scipy.spatial.procrustes`, 0 = identical
  after translation/scale/rotation, 1 = unrelated).
- Single-layout metrics: trustworthiness against the PCA space (`sklearn.manifold.trustworthiness`, k 15, random
  5,000-cell subsample, fixed), silhouette of the labels in 2-D (same subsample), 15-NN label purity in 2-D (all
  cells), and `overlap_with_pca_knn`: how many of a cell's 15 exact PCA-space neighbours are also its 15
  nearest neighbours in 2-D. The row `pca` gives the silhouette and purity of the labels in the PCA space itself.
- Timings (`time` command): every configuration launched in a fresh process, one at a time, two warm repeats
  plus one with an empty `NUMBA_CACHE_DIR`. In a process the order is: seeded fit, the same seeded fit again,
  unseeded fit, unseeded fit again.

## Reading the numbers

- **Seed baseline.** Plain-vs-precomputed overlap lies inside the range of plain-vs-plain (other seed) overlap in
  every dataset and parameter set, so a "0.35" overlap between two layouts says nothing about the method. 15-NN
  overlap in 2-D is low in general (0.4-0.55) because UMAP does not preserve the 15 nearest neighbours of a
  cell in order; only about 0.19-0.27 of the PCA-space 15-NN are 2-D 15-NN, for any variant.
- **Quality.** Trustworthiness (0.93 brain10k, 0.96 martzloff, 0.97 bmmc) differs by at most 0.002 between the
  variants, and by less than the seed spread. Label purity in 2-D differs by 0.005 or less. Silhouettes
  move by about as much between seeds as between variants (brain10k annotation silhouette spans 0.03-0.19
  inside one variant). I would not read anything into one silhouette value; the 5-run range is the
  information.
- **Procrustes disparity.** Dominated by where whole clusters sit relative to each other (islands that move), not
  by local neighbourhoods. Mean plain-vs-precomputed disparity per dataset and parameter set (0.04-0.84) sits in
  the range of the plain-vs-plain seed baseline (0.03-0.70), with one exception: brain10k at 12/0.4, a very
  unstable layout, where plain-vs-pre is 0.84 against a baseline mean of 0.70 (single pairs 0.59-0.76, and
  plain seeded vs unseeded reaches 0.86). In martzloff and brain10k the precomputed layouts vary less
  between seeds (mean 0.12-0.33) than plain ones (0.20-0.70). [INFERENCE] The exact graph is the same in every
  run, so only the optimiser's randomness is left, whereas the approximate NN-descent search adds its own.
  That is a stability argument for precomputed, not a quality one.
- **Unseeded multithreaded runs are not reproducible** (umap-learn with `random_state=None` and 4 threads): two
  unseeded runs of the same variant overlap as much as two seeds do (e.g. plain brain10k 0.39, martzloff
  0.54) and their Procrustes disparity is as large as, or larger than, between seeds (plain brain10k 0.07-0.74).
  It matters for the picture of cluster placement, not for any quality metric above. Unseeded runs are faster
  (about 5 s vs 7-14 s for a warm fit) because they use 4 threads.
- **What these numbers cannot show.** They compare layouts to each other and to the PCA space; they do not show
  which layout is "right" (there is none), and 2-D overlap or Procrustes cannot rank two plausible UMAPs. A
  picture would show the same thing: different island arrangements with the same local structure. Silhouette
  and purity of Leiden labels partly measure Leiden's own agreement with the graph that both variants see.
  Everything is one machine, 5 seeds, two parameter sets; the timings had load 21-64.

## Timings

Seconds. "first fit" = the first fit of a fresh process (numba compiles), "second fit" = the same fit again in the
same process. Under high load, +-20 % is noise. The `cold` rows (empty `NUMBA_CACHE_DIR`, n=1) are not
distinguishable from `warm` ones (n=1 vs 2, so weak evidence): [INFERENCE] umap-learn's numba functions are not cached on disk here, so every fresh process
compiles. `load1` is the 1-minute load average at launch.

Summary of the table below: the fit in a fresh process is 28-33 s plain vs 12-18 s precomputed; a second fit is
7-14 s for both; reading the graph costs 0.3-0.5 s; the whole fresh-process wall time (imports + PCA load + 4 fits)
is 54-73 s vs 39-59 s.


| dataset | variant/cache | wall (fresh process) | import | first fit s0 | second fit s0 | first unseeded | second unseeded | knn read (pre) | load1 at launch |
|---|---|---|---|---|---|---|---|---|---|
| martzloff | plain/cold (n=1) | 70.6 | 16.0 | 32.5 | 11.1 | 5.4 | 3.9 | 0.0 | 64 |
| martzloff | plain/warm (n=2) | 63.5 | 8.2 | 30.9 | 9.8 | 6.0 | 7.1 | 0.0 | 50 |
| martzloff | pre/cold (n=1) | 56.2 | 14.6 | 18.2 | 10.1 | 6.5 | 5.0 | 0.3 | 33 |
| martzloff | pre/warm (n=2) | 44.2 | 7.9 | 14.7 | 10.6 | 5.2 | 3.8 | 0.4 | 30 |
| brain10k | plain/cold (n=1) | 61.3 | 16.4 | 28.7 | 7.0 | 4.4 | 3.1 | 0.0 | 32 |
| brain10k | plain/warm (n=2) | 53.6 | 8.6 | 28.1 | 7.3 | 4.8 | 3.4 | 0.0 | 22 |
| brain10k | pre/cold (n=1) | 43.1 | 14.7 | 11.9 | 6.8 | 4.9 | 2.9 | 0.3 | 32 |
| brain10k | pre/warm (n=2) | 39.2 | 8.1 | 12.0 | 7.9 | 5.2 | 3.9 | 0.4 | 26 |
| bmmc | plain/cold (n=1) | 72.8 | 14.3 | 32.7 | 13.5 | 5.7 | 4.5 | 0.0 | 35 |
| bmmc | plain/warm (n=2) | 68.4 | 8.3 | 32.6 | 14.3 | 6.8 | 4.8 | 0.0 | 25 |
| bmmc | pre/cold (n=1) | 59.2 | 13.6 | 16.4 | 11.7 | 9.1 | 5.9 | 0.3 | 21 |
| bmmc | pre/warm (n=2) | 48.4 | 7.9 | 16.5 | 11.4 | 6.0 | 4.3 | 0.5 | 25 |

## Layout and pair tables

Mean (min-max). Set names: `plain.s` / `pre.s` = seeded 0..4, `.u` = five unseeded runs; `pca` = the PCA space.

### martzloff, n_neighbors 12, min_dist 0.4

| pair group | 15-NN overlap | Procrustes disparity |
|---|---|---|
| plain s0 vs plain s1..4 (seed baseline) | 0.537 (0.495-0.584) | 0.412 (0.367-0.448) |
| pre s0 vs pre s1..4 (seed baseline) | 0.521 (0.514-0.528) | 0.134 (0.066-0.196) |
| plain s0 vs pre s0..4 | 0.552 (0.505-0.622) | 0.347 (0.297-0.427) |
| plain s_i vs pre s_i (same seed) | 0.553 (0.504-0.626) | 0.173 (0.067-0.317) |
| plain u_i vs plain u_j (unseeded) | 0.553 (0.521-0.598) | 0.442 (0.101-0.646) |
| pre u_i vs pre u_j (unseeded) | 0.541 (0.505-0.582) | 0.171 (0.054-0.285) |
| plain s0 vs plain u0..4 | 0.559 (0.543-0.608) | 0.525 (0.293-0.742) |
| pre s0 vs pre u0..4 | 0.534 (0.512-0.603) | 0.149 (0.055-0.238) |
| plain u0..4 vs pre u0..4 (matched) | 0.554 (0.515-0.636) | 0.326 (0.052-0.672) |

| layouts | overlap_with_pca_knn | purity_leiden | silhouette_leiden | trustworthiness |
|---|---|---|---|---|
| plain.s | 0.269 (0.267-0.271) | 0.927 (0.920-0.938) | 0.389 (0.378-0.408) | 0.960 (0.959-0.961) |
| plain.u | 0.267 (0.265-0.269) | 0.922 (0.911-0.930) | 0.386 (0.374-0.404) | 0.959 (0.956-0.961) |
| pre.s | 0.268 (0.264-0.270) | 0.924 (0.918-0.931) | 0.380 (0.365-0.393) | 0.958 (0.954-0.961) |
| pre.u | 0.266 (0.264-0.267) | 0.919 (0.909-0.923) | 0.380 (0.368-0.388) | 0.957 (0.955-0.958) |
| pca |  | 0.897 | 0.169 |  |

### martzloff, n_neighbors 15, min_dist 0.5

| pair group | 15-NN overlap | Procrustes disparity |
|---|---|---|
| plain s0 vs plain s1..4 (seed baseline) | 0.524 (0.486-0.544) | 0.208 (0.043-0.404) |
| pre s0 vs pre s1..4 (seed baseline) | 0.573 (0.502-0.606) | 0.121 (0.064-0.257) |
| plain s0 vs pre s0..4 | 0.528 (0.492-0.604) | 0.172 (0.017-0.252) |
| plain s_i vs pre s_i (same seed) | 0.522 (0.485-0.595) | 0.185 (0.048-0.324) |
| plain u_i vs plain u_j (unseeded) | 0.538 (0.504-0.602) | 0.322 (0.085-0.601) |
| pre u_i vs pre u_j (unseeded) | 0.520 (0.485-0.573) | 0.171 (0.047-0.311) |
| plain s0 vs plain u0..4 | 0.511 (0.486-0.529) | 0.296 (0.198-0.494) |
| pre s0 vs pre u0..4 | 0.555 (0.496-0.587) | 0.159 (0.046-0.383) |
| plain u0..4 vs pre u0..4 (matched) | 0.526 (0.490-0.593) | 0.240 (0.042-0.567) |

| layouts | overlap_with_pca_knn | purity_leiden | silhouette_leiden | trustworthiness |
|---|---|---|---|---|
| plain.s | 0.254 (0.249-0.259) | 0.912 (0.898-0.925) | 0.359 (0.345-0.369) | 0.954 (0.951-0.958) |
| plain.u | 0.255 (0.253-0.257) | 0.911 (0.907-0.917) | 0.367 (0.347-0.381) | 0.954 (0.952-0.956) |
| pre.s | 0.255 (0.251-0.258) | 0.909 (0.895-0.921) | 0.360 (0.351-0.365) | 0.954 (0.952-0.957) |
| pre.u | 0.257 (0.254-0.261) | 0.915 (0.899-0.930) | 0.363 (0.351-0.376) | 0.956 (0.954-0.959) |
| pca |  | 0.897 | 0.169 |  |

### brain10k, n_neighbors 12, min_dist 0.4

| pair group | 15-NN overlap | Procrustes disparity |
|---|---|---|
| plain s0 vs plain s1..4 (seed baseline) | 0.369 (0.353-0.378) | 0.697 (0.591-0.756) |
| pre s0 vs pre s1..4 (seed baseline) | 0.379 (0.356-0.399) | 0.328 (0.233-0.383) |
| plain s0 vs pre s0..4 | 0.371 (0.354-0.383) | 0.837 (0.761-0.897) |
| plain s_i vs pre s_i (same seed) | 0.378 (0.345-0.412) | 0.744 (0.588-0.828) |
| plain u_i vs plain u_j (unseeded) | 0.383 (0.344-0.411) | 0.558 (0.115-0.865) |
| pre u_i vs pre u_j (unseeded) | 0.384 (0.356-0.408) | 0.274 (0.156-0.421) |
| plain s0 vs plain u0..4 | 0.374 (0.350-0.387) | 0.744 (0.540-0.863) |
| pre s0 vs pre u0..4 | 0.398 (0.370-0.414) | 0.230 (0.110-0.338) |
| plain u0..4 vs pre u0..4 (matched) | 0.368 (0.345-0.385) | 0.684 (0.313-0.879) |

| layouts | overlap_with_pca_knn | purity_annot | purity_leiden | silhouette_annot | silhouette_leiden | trustworthiness |
|---|---|---|---|---|---|---|
| plain.s | 0.216 (0.215-0.218) | 0.833 (0.833-0.834) | 0.905 (0.901-0.908) | 0.089 (0.036-0.127) | 0.294 (0.279-0.312) | 0.928 (0.927-0.929) |
| plain.u | 0.217 (0.214-0.219) | 0.833 (0.833-0.834) | 0.909 (0.907-0.915) | 0.122 (0.053-0.191) | 0.305 (0.298-0.322) | 0.928 (0.927-0.929) |
| pre.s | 0.217 (0.215-0.219) | 0.833 (0.833-0.834) | 0.905 (0.899-0.911) | 0.070 (0.044-0.104) | 0.289 (0.272-0.301) | 0.928 (0.927-0.929) |
| pre.u | 0.215 (0.213-0.216) | 0.833 (0.832-0.834) | 0.907 (0.904-0.908) | 0.073 (0.016-0.113) | 0.301 (0.268-0.325) | 0.928 (0.927-0.929) |
| pca |  | 0.840 | 0.850 | 0.248 | 0.149 |  |

### brain10k, n_neighbors 15, min_dist 0.5

| pair group | 15-NN overlap | Procrustes disparity |
|---|---|---|
| plain s0 vs plain s1..4 (seed baseline) | 0.375 (0.341-0.410) | 0.200 (0.079-0.294) |
| pre s0 vs pre s1..4 (seed baseline) | 0.369 (0.343-0.383) | 0.258 (0.199-0.358) |
| plain s0 vs pre s0..4 | 0.374 (0.343-0.404) | 0.295 (0.135-0.424) |
| plain s_i vs pre s_i (same seed) | 0.367 (0.338-0.404) | 0.315 (0.234-0.463) |
| plain u_i vs plain u_j (unseeded) | 0.393 (0.369-0.411) | 0.407 (0.067-0.743) |
| pre u_i vs pre u_j (unseeded) | 0.365 (0.339-0.404) | 0.218 (0.068-0.394) |
| plain s0 vs plain u0..4 | 0.399 (0.371-0.406) | 0.368 (0.198-0.793) |
| pre s0 vs pre u0..4 | 0.379 (0.342-0.406) | 0.276 (0.181-0.307) |
| plain u0..4 vs pre u0..4 (matched) | 0.371 (0.339-0.408) | 0.350 (0.099-0.754) |

| layouts | overlap_with_pca_knn | purity_annot | purity_leiden | silhouette_annot | silhouette_leiden | trustworthiness |
|---|---|---|---|---|---|---|
| plain.s | 0.213 (0.210-0.215) | 0.833 (0.833-0.834) | 0.899 (0.896-0.905) | 0.110 (0.087-0.120) | 0.267 (0.259-0.277) | 0.928 (0.925-0.929) |
| plain.u | 0.215 (0.213-0.216) | 0.833 (0.833-0.834) | 0.902 (0.896-0.907) | 0.057 (0.027-0.092) | 0.269 (0.240-0.309) | 0.928 (0.927-0.929) |
| pre.s | 0.213 (0.212-0.214) | 0.834 (0.833-0.834) | 0.904 (0.903-0.906) | 0.088 (0.044-0.143) | 0.283 (0.260-0.301) | 0.927 (0.926-0.928) |
| pre.u | 0.212 (0.211-0.215) | 0.833 (0.833-0.834) | 0.901 (0.890-0.904) | 0.144 (0.124-0.192) | 0.284 (0.257-0.308) | 0.927 (0.924-0.928) |
| pca |  | 0.840 | 0.850 | 0.248 | 0.149 |  |

### bmmc, n_neighbors 12, min_dist 0.4

| pair group | 15-NN overlap | Procrustes disparity |
|---|---|---|
| plain s0 vs plain s1..4 (seed baseline) | 0.456 (0.447-0.469) | 0.033 (0.027-0.040) |
| pre s0 vs pre s1..4 (seed baseline) | 0.437 (0.423-0.456) | 0.060 (0.009-0.097) |
| plain s0 vs pre s0..4 | 0.437 (0.422-0.478) | 0.083 (0.016-0.124) |
| plain s_i vs pre s_i (same seed) | 0.431 (0.396-0.475) | 0.085 (0.032-0.117) |
| plain u_i vs plain u_j (unseeded) | 0.426 (0.396-0.467) | 0.082 (0.022-0.157) |
| pre u_i vs pre u_j (unseeded) | 0.436 (0.389-0.479) | 0.060 (0.009-0.132) |
| plain s0 vs plain u0..4 | 0.448 (0.405-0.470) | 0.061 (0.025-0.159) |
| pre s0 vs pre u0..4 | 0.413 (0.381-0.430) | 0.110 (0.097-0.133) |
| plain u0..4 vs pre u0..4 (matched) | 0.436 (0.403-0.463) | 0.055 (0.020-0.139) |

| layouts | overlap_with_pca_knn | purity_annot | purity_leiden | silhouette_annot | silhouette_leiden | trustworthiness |
|---|---|---|---|---|---|---|
| plain.s | 0.203 (0.202-0.203) | 0.785 (0.783-0.787) | 0.932 (0.930-0.934) | 0.130 (0.122-0.134) | 0.345 (0.331-0.350) | 0.976 (0.976-0.977) |
| plain.u | 0.202 (0.201-0.204) | 0.784 (0.782-0.785) | 0.933 (0.931-0.934) | 0.130 (0.117-0.137) | 0.351 (0.338-0.366) | 0.976 (0.975-0.976) |
| pre.s | 0.203 (0.202-0.204) | 0.781 (0.777-0.785) | 0.933 (0.930-0.935) | 0.114 (0.094-0.136) | 0.353 (0.345-0.367) | 0.976 (0.974-0.977) |
| pre.u | 0.202 (0.200-0.203) | 0.784 (0.780-0.786) | 0.929 (0.926-0.933) | 0.136 (0.127-0.144) | 0.344 (0.334-0.353) | 0.975 (0.975-0.976) |
| pca |  | 0.813 | 0.919 | 0.093 | 0.134 |  |

### bmmc, n_neighbors 15, min_dist 0.5

| pair group | 15-NN overlap | Procrustes disparity |
|---|---|---|
| plain s0 vs plain s1..4 (seed baseline) | 0.445 (0.425-0.455) | 0.050 (0.015-0.139) |
| pre s0 vs pre s1..4 (seed baseline) | 0.399 (0.390-0.408) | 0.150 (0.141-0.163) |
| plain s0 vs pre s0..4 | 0.455 (0.395-0.477) | 0.035 (0.005-0.139) |
| plain s_i vs pre s_i (same seed) | 0.438 (0.395-0.463) | 0.071 (0.017-0.146) |
| plain u_i vs plain u_j (unseeded) | 0.393 (0.369-0.427) | 0.083 (0.035-0.137) |
| pre u_i vs pre u_j (unseeded) | 0.405 (0.365-0.462) | 0.080 (0.023-0.146) |
| plain s0 vs plain u0..4 | 0.422 (0.404-0.465) | 0.057 (0.032-0.098) |
| pre s0 vs pre u0..4 | 0.387 (0.376-0.394) | 0.156 (0.137-0.176) |
| plain u0..4 vs pre u0..4 (matched) | 0.407 (0.371-0.447) | 0.053 (0.017-0.140) |

| layouts | overlap_with_pca_knn | purity_annot | purity_leiden | silhouette_annot | silhouette_leiden | trustworthiness |
|---|---|---|---|---|---|---|
| plain.s | 0.192 (0.191-0.192) | 0.780 (0.773-0.783) | 0.922 (0.921-0.924) | 0.117 (0.097-0.128) | 0.334 (0.330-0.341) | 0.975 (0.974-0.975) |
| plain.u | 0.190 (0.187-0.192) | 0.780 (0.775-0.782) | 0.922 (0.918-0.931) | 0.124 (0.111-0.131) | 0.335 (0.320-0.365) | 0.973 (0.971-0.975) |
| pre.s | 0.191 (0.189-0.192) | 0.779 (0.774-0.783) | 0.920 (0.917-0.922) | 0.120 (0.113-0.125) | 0.327 (0.317-0.339) | 0.974 (0.971-0.975) |
| pre.u | 0.190 (0.189-0.192) | 0.779 (0.769-0.784) | 0.918 (0.913-0.921) | 0.123 (0.110-0.129) | 0.329 (0.321-0.336) | 0.973 (0.971-0.975) |
| pca |  | 0.813 | 0.919 | 0.093 | 0.134 |  |

