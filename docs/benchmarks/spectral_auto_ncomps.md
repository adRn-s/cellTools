# Automatic number of components for cellSpectral-atac: stable, but it loses label information

Script `spectral_auto_ncomps.py`; data `spectral_auto_ncomps.tsv` (dataset, k, seed, metric, value), `spectral_auto_ncomps_k.tsv`
(k chosen per rule, per seed; seed -1 = median used for scoring), `spectral_auto_ncomps_labels_*.tsv` (label sizes).
cellSpectral-atac (current build, 50 components, seeds 0-4), npcs.rs elbow / asymptote / with_floor / ensemble_sizes ported
faithfully. One run per setting; Leiden ARI seed sd 0.006-0.02 (mean over datasets, in the tsv).

## How the rules are applied

`all`: ev / sum(ev) over the 50 eigenvalues treated as variance ratios (depth axis included). `nd`: depth axis left out of the
curve (ev[1:]), k = rule + 1 so the depth column stays. `_sv`: eigenvalue read as singular value (ev^2). The k chosen is the same
for `all` and `nd` with asymptote (the first eigenvalue towers, the rule's own dominant-first guard takes over); elbow differs a lot
(`elbow_all` 3-6, `elbow_nd` 4-12). k per seed is almost seed independent (differs by at most 1-2 only in brain10k_peaks,
shareseq_brain, and `_sv`), so the rule itself is stable; the embedding at that k is what the seeds disagree on.

## k chosen (median over seeds), embedding columns

| rule | archr_High | archr_Low | brain10k | brain10k_peaks | shareseq_brain | shareseq_skin |
|---|---|---|---|---|---|---|
| elbow (all / nd) | 6 / 11 | 4 / 12 | 5 / 8 | 5 / 8 | 3 / 4 | 3 / 10 |
| asymptote 0.1 (all = nd) | 12 | 11 | 9 | 8 | 5 | 10 |
| asymptote 0.05 / 0.2 (nd) | 16 / 10 | 13 / 7 | 13 / 5 | 13 / 5 | 9 / 4 | 12 / 7 |
| ensemble 0.1: k, 2k, 4k (nd) | 12, 23, 45 | 11, 21, 41 | 9, 17, 33 | 8, 15, 29 | 5, 9, 17 | 10, 19, 37 |

## Effect against 50 components (means over 5 seeds)

Leiden ARI (kNN accuracy changes by < 0.01 except where noted) and kNN-set overlap between seeds (k = 15):

| dataset | Leiden ARI k=50 | asym 0.1 | ens 2k | overlap k=50 | asym 0.1 | ens 2k |
|---|---|---|---|---|---|---|
| archr_High | 0.938 | 0.827 | 0.934 | 0.903 | 1.000 | 1.000 |
| archr_Low | 0.939 | 0.627 | 0.719 | 0.730 | 1.000 | 0.998 |
| brain10k | 0.140 | 0.103 | 0.113 | 0.832 | 1.000 | 1.000 |
| brain10k_peaks | 0.173 | 0.110 | 0.126 | 0.836 | 1.000 | 1.000 |
| shareseq_brain | 0.159 | 0.181 | 0.176 | 0.667 | 0.999 | 0.983 |
| shareseq_skin | 0.344 | 0.304 | 0.337 | 0.376 | 1.000 | 0.960 |

(`asym 0.1` is the k in the table above, `ens 2k` the doubled one; shareseq_brain 30 and 50 are identical: only 30 comps appear
usable there, not investigated.) kNN accuracy: shareseq_brain 0.410 (50) vs 0.445-0.459 (5-10 comps), shareseq_skin 0.710 vs 0.692
(k=10) and 0.715 (k=19-20); the others within 0.005. KMeans ARI is not monotone in k (archr_Low 0.96 at k=10 vs 0.90 at 50).

## Seed instability on skin

It disappears with a lower k: overlap 1.000 at k=10 and 12, 0.960 at 19, 0.914 at 20, 0.54 at 30, 0.376 at 50. At k=10 (asymptote)
kNN accuracy 0.692 vs 0.710 and Leiden ARI 0.304 vs 0.344 (a loss of 0.04, 2-6 seed sd). At k=19-20 labels equal or exceed
the 50-comp ones (Leiden 0.337-0.354, accuracy 0.715) with overlap 0.91-0.96.

## Where a lower k loses label agreement

* archr_Low (cell lines, 10 labels): Leiden ARI 0.939 at 41-50 comps, 0.869 at 30, 0.72-0.74 at 21-22, 0.63 at 10-13. A big loss with any
  rule; the labels are mostly recovered by kNN (0.998) but the Leiden partition needs the trailing components.
* archr_High: 0.938 (>= 30), 0.918 (20), 0.827 (12). brain10k / brain10k_peaks: Leiden ARI falls 0.14 -> 0.10 and 0.17 -> 0.11 at asymptote k
  (absolute values are low in all cases: the labels are not recovered by clustering at any k).
* Elbow on `all` (3-6 comps) is worse everywhere (archr_Low 4 comps: Leiden 0.36, kNN accuracy 0.957; skin 3 comps: 0.11, 0.51).
* Rare labels (recall of the 3 smallest labels, kNN majority vote): skin (Schwann 149, Melanocyte 175, Sebaceous 178) loses only at
  k <= 7 (third label recall 0.43 at 7, 0.63 at 10, 0.69-0.75 at 12-50; the first label is below 0.04 at every k, 0.004 at 50); archr_Low
  smallest label (MCF7, 44 cells) recall 0.82 at k=7, 1.0 from 10. shareseq_brain (NSC 10, IN04 18, IN05 21) recall about 0 at every k
  (kNN accuracy 0.41-0.46). brain10k has smallest labels of 1-6 cells: per-label numbers there carry no information.
  (A kNN vote undercounts rare types; Leiden per-label recall was not computed.)

## Not verified

One run per setting. Chosen k scored is the median over seeds, not each seed's own k. Fixed iteration count (30) not changed: whether more
power iterations remove the instability at 50 comps was not tested. Interaction with cellNeighbors `-k` and Leiden resolution not
tested; Leiden ARI comparisons used resolution 1 and one restart. Silhouette, kNN-overlap noise floor and per-label F1 are in the tsv.
