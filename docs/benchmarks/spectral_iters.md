# cellSpectral-atac: what more subspace iterations cost and buy, and a stopping rule

> Numbers were measured with temporary env hooks `CELLSPECTRAL_ITERS` (default 30) and `CELLSPECTRAL_TRACE=1` that are not on master. Master has
> `--iters` (default 100, chosen from this table); the per-iteration trace and the stopping rule were not merged. `spectral_iters.py` needs those hooks
> to re-run (its `curve` stage needs the trace; the other stages work with `--iters`).

Archived branch `analysis/spectral-iters` (commit a32db34) keeps the hooks; docs and TSVs are on master. Script `spectral_iters.py`, data `spectral_iters.tsv` (long: dataset, stage, key, seed, metric, value) and
`spectral_iters_curve.tsv` (per-iteration change, seeds 0-2, 400 iterations). Experiment-only Rust in `rust/src/spectral.rs`:
env `CELLSPECTRAL_ITERS` (default 30) and `CELLSPECTRAL_TRACE=1` (prints `TRACE iter m ang res` per iteration). Not a final interface.

Setup: 16 threads, shared 128-core machine, 1-minute load 13 to 44 during the runs (in the TSV, `load1`). Seeds 0, 1, 2 (quality: 3 seeds; snap: 2).
"Overlap" = mean k=15 kNN-set overlap of seed s with seed 0 on all 50 components (mean of s=1,2). Leiden = cellNeighbors -k 15 + cellCluster, res 1, 1 restart,
Leiden seed = embedding seed.

## Cost and gain (time = mean of 2 repeats; RSS does not depend on iterations)

| dataset (cells) | RSS MB | iters | s | overlap | Leiden ARI vs labels | Leiden ARI vs seed 0 |
|---|---|---|---|---|---|---|
| shareseq_skin (34205) | 4810 | 30 / 50 / 100 / 200 / 400 | 32 / 48 / 90 / 165 / 347 | 0.374 / 0.495 / 0.704 / 0.925 / 0.994 | 0.345 / - / 0.344 / - / 0.340 | 0.866 / - / 0.884 / - / 0.905 |
| brain10k_peaks (9716) | 3110 | same | 15.5 / 22 / 41 / 81 / 157 | 0.837 / 0.954 / 0.999 / 1.000 / 1.000 | 0.173 / - / 0.166 / - / 0.157 | 0.639 / - / 0.663 / - / 0.658 |
| archr_High (13753) | 3040 | same | 14.7 / 23 / 38.5 / 77 / 147 | 0.906 / 0.968 / 0.998 / 1.000 / 1.000 | 0.938 / - / 0.938 / - / 0.938 | 0.964 / - / 0.980 / - / 0.986 |
| shareseq_brain (1197) | 232 | same | 1.25 / 1.6 / 2.65 / 4.6 / 9.5 | 0.669 / 0.796 / 0.976 / 1.000 / 1.000 | 0.164 / - / 0.168 / - / 0.156 | 0.511 / - / 0.671 / - / 0.609 |

(Overlap at 50 and 200 is from the 2-seed `snap` stage; at 30/100/400 from the 3-seed `quality` stage.)
Cost is linear: about 0.85 s/iteration on skin, 0.4 on brain10k_peaks/archr_High, 0.02 on shareseq_brain, plus a few seconds fixed.
Timing noise: the two repeats differ by 0 to 11 % (skin 30 iterations: 30.4 vs 33.8 s; 100: 87 vs 94 s; the other sets mostly under 3 %), at load 13 to 44; no repeat was an outlier,
but absolute seconds on a quiet machine may differ. RSS is stable within 0.3 %.

Leiden ARI vs labels does not improve with iterations on any set (skin 0.345 to 0.340, brain10k_peaks 0.173 to 0.157: flat within seed noise).
Seed-to-seed Leiden ARI is NOT a convergence measure here: on brain10k_peaks the kNN graphs are identical (overlap 1.000) yet Leiden ARI between seeds is 0.66,
because Leiden itself is seeded. More iterations buy graph reproducibility, not label agreement.

## Convergence curves (first m block columns; ang = 1 - mean principal-angle cosine to previous iterate, res = relative residual)

| iter | skin ang50 / res50 | brain10k_peaks ang50 / res50 | archr_High ang50 / res50 | shareseq_brain ang50 / res50 |
|---|---|---|---|---|
| 10 | 1.6e-3 / 7e-4 | 0.15 / 3.6e-3 | 2.5e-3 / 9e-4 | 0.32 / 0.071 |
| 30 | 1.2e-4 / 2.0e-4 | 0.043 / 2.0e-3 | 4.7e-5 / 1.3e-4 | 0.13 / 0.046 |
| 100 | 6.1e-6 / 4.5e-5 | 7.6e-3 / 8.9e-4 | 1.3e-6 / 2.1e-5 | 0.046 / 0.027 |
| 400 | 1.0e-7 / 6e-6 | 1.2e-4 / 1.2e-4 | 2e-10 / 2.6e-7 | 6e-4 / 3.7e-3 |

The leading 10 columns settle within about 10 to 30 iterations on all sets; the trailing ones sit on the flat bulk and decide the kNN graph.

## Stopping on the block change does not work

First iteration under tolerance (mean over 3 seeds) and the seed overlap if each seed stops there (400 = cap, never reached):

| rule (m = 50) | skin | brain10k_peaks | archr_High | shareseq_brain |
|---|---|---|---|---|
| ang < 1e-2 | 6 -> 0.19 | 93 -> 0.98 | 8 -> 0.64 | 279 -> 1.00 |
| ang < 1e-3 | 13 -> 0.25 | 226 -> 1.00 | 13 -> 0.74 | 376 -> 1.00 |
| ang < 1e-4 | 33 -> 0.39 | 357 -> 1.00 | 24 -> 0.87 | 400 -> 1.00 |
| ang < 1e-6 | 188 -> 0.91 | 400 -> 1.00 | not run | not run |
| res < 1e-4 | 53 -> 0.51 | 362 -> 1.00 | 35 -> 0.93 | 400 -> 1.00 |
| res < 1e-5 | 272 -> 0.97 | 400 -> 1.00 | not run | not run |

The per-iteration change is tiny on skin while the graph is still unconverged (slow geometric rate on the flat bulk: change is about error times (1 - rate)),
and large on brain10k_peaks and shareseq_brain while the graph is already fine. Tolerances 1e-2 to 1e-4 stop skin at 6 to 33 iterations (overlap under 0.4); a tolerance that
gives skin >= 0.95 (res 1e-5, or ang 1e-6 gives 0.91) pays about 270 to 400 iterations on brain10k_peaks (cap) as well. No block-change tolerance meets
"overlap >= 0.95 on skin without paying 400 on easy data".

## A data-side rule that does

Run at checkpoints 25/50/100/200/400 and compare the kNN graph (k = 15, all components) of checkpoint t with t/2 of the same seed:

| t | skin | brain10k_peaks | archr_High | shareseq_brain |
|---|---|---|---|---|
| 50 | 0.586 | 0.837 | 0.919 | 0.744 |
| 100 | 0.658 | 0.969 | 0.977 | 0.852 |
| 200 | 0.803 | 0.999 | 0.998 | 0.982 |
| 400 | 0.948 | 1.000 | 1.000 | 1.000 |

Stop when self-overlap with t/2 >= 0.95. That stops at 100 (brain10k_peaks, seed overlap 0.999; archr_High 0.998), 200 (shareseq_brain, 1.000) and runs to the 400 cap on skin
(0.994). Not implemented in Rust: only measured here from separate runs at each count (iterations are deterministic given the seed, so the numbers are what a stop at that
checkpoint gives). The check itself (Ritz embedding of the block and a kNN of a sample of cells) was not timed.

## Not verified

- No stopping rule was implemented in Rust; the cost of the checkpoint check is unmeasured.
- Four datasets only; 3 seeds (2 for `snap`). Leiden ARI seed-to-seed mixes embedding and Leiden randomness.
- The 0.95 threshold and the doubling checkpoints were chosen after seeing these data (4 sets, so a fit, not a held-out test); skin lands at 0.948, just under it.
- Overlap uses all 50 components of the output (the diag's convention), not components 2:30.
- Timing on a shared machine (load 13 to 44).
