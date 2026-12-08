# Why the k=15 kNN graph of cellSpectral-atac differs between seeds on SHARE-seq skin

> Numbers were measured with a temporary env hook `CELLSPECTRAL_ITERS` (default 30) that is not on master; master has the real flag `--iters`
> (see the README row of `cellSpectral-atac`). `spectral_seed_skin.py` needs that hook to re-run: pass `--iters N` instead.

Script `spectral_seed_skin.py`; numbers `spectral_seed_skin_{default,iters100,iters400}.tsv` (long: dataset, tag, seed, metric,
value; mean over seeds 1-4 vs seed 0). SHARE-seq skin, 34205 cells passing QC, 50000 features, 50 components.

## Cause: the subspace iteration in `spectral_cosine` is not converged (fixed 30 iterations, block of n_comps + 20, no tolerance)

The seed only draws the random start block (ChaCha8); feature selection is deterministic (sorted by count, ties by index), so
hypothesis 3 is out. After 30 iterations the leading components are converged and the trailing ones are not:

| iterations | kNN overlap, all 50 | first 20 | first 30 | subspace cosine (mean), all 50 | first 30 |
|---|---|---|---|---|---|
| 30 (current) | 0.376 | 0.914 | 0.540 | 0.797 | 0.908 |
| 100 | 0.712 | 0.9995 | 0.928 | 0.969 | 0.999 |
| 400 | 0.994 | 1.000 | 1.000 | 1.000 | 1.000 |

At 30 iterations the first 5 and 10 components are identical across seeds (overlap 1.000, cosine 1.000). The eigenvalues
(identical across seeds) are 1, 0.045, 0.022, 0.018, 0.016, 0.009, ... 0.0023 (c16), 0.0019 (c20), then a flat bulk at 0.0018
from c25 to c50: the gaps there are ~1e-4 relative to the 0.0018 level, so the convergence ratio is near 1 and 30 iterations
cannot separate them (hypothesis 1, near-degenerate trailing components, is the reason it is slow, but with enough iterations
the vectors do become deterministic: overlap 1.000 at 400). The kNN distance contrast d15/d1 is 1.13 (median): neighbours
are nearly equidistant in 50 dimensions, so small rotations of the noise components reshuffle the k=15 set (hypothesis 4, an
amplifier, not a cause).

## Does it matter downstream? Little for labels, some for the clustering itself

Leiden (k=15, resolution 1, one restart, seed = embedding seed), 30 iterations: ARI vs labels 0.344 +- 0.003 (all components),
0.360 +- 0.009 (components 2-30); ARI between seed 0 and seed s clusterings 0.865 (min 0.838) for all components, 0.831 for 2-30;
14 clusters for all seeds, 15.2 on average for 2-30. So clusters move by about 15 % ARI between seeds, while accuracy
against labels does not, because the labels are carried by the converged leading components.
Not measured: Leiden ARI after more iterations (the 100/400 runs skipped Leiden), nor other datasets at 100/400 iterations.

## Change on this branch (flagged)

`rust/src/spectral.rs`: the iteration count is read from env `CELLSPECTRAL_ITERS` (default 30, behaviour unchanged). It exists
only to run the experiment. A real fix would be a `--iters` flag or a residual-based stop, and a decision on the default.
Cost: runtime is roughly linear in iterations (skin, 5 seeds: 100 it ~ a few minutes per seed, 400 it ~ 4x that).
