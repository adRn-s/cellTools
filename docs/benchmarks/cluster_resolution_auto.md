# Leiden resolution: `1.0` and `--resolution auto`

This note covers `cellCluster --resolution` (in cellStudio: `cluster.resolution` and the Explore sweep).
`auto` is a stability diagnostic. It does not recommend a resolution.

## The rule

- Default: `--resolution 1.0`.
- `--resolution auto`: the tool walks the grid from `--resolution-min` to `--resolution-max`
  (default 0.2 to 2.0, step 0.2). At each resolution it runs Leiden with `--auto-seeds` (5) seeds and
  compares the runs by pairwise ARI. It picks the finest resolution before the mean ARI first drops below
  `--auto-min-ari` (0.9). The tool prints the table of clusters, seed ARI and modularity per resolution.

The choice answers "how fine can I cluster and still get the same result with another seed?". It does
not answer "which resolution matches the cell types?".

## Results

k = 15 graph, mean of 3 seeds, labels from the published cell types (brain10k has none here).

| Dataset | Setting | Chosen resolution per seed | Clusters | ARI | NMI | Seed stability |
|---|---|---|---|---|---|---|
| SHARE-seq brain ATAC | 1.0 | 1 | 4.7 | 0.194 | 0.334 | 0.840 |
| | auto | 0.4, 0.8, 0.8 | 2.7 | 0.151 | 0.306 | 0.778 |
| SHARE-seq skin ATAC | 1.0 | 1 | 14.0 | 0.341 | 0.497 | 0.919 |
| | auto | 1, 1, 1 | 14.0 | 0.341 | 0.497 | 0.919 |
| BMMC RNA | 1.0 | 1 | 64.3 | 0.187 | 0.466 | 0.980 |
| | auto | 0.6, 2, 0.6 | 64.0 | 0.206 | 0.465 | 0.723 |
| BMMC ATAC | 1.0 | 1 | 69.7 | 0.167 | 0.481 | 0.945 |
| | auto | 0.4, 1.6, 1.8 | 72.0 | 0.177 | 0.483 | 0.648 |
| brain10k RNA | 1.0 | 1 | 30.3 | - | - | 0.775 |
| | auto | 0.2 | 14.3 | - | - | 0.987 |
| brain10k ATAC | 1.0 | 1 | 21.3 | - | - | 0.686 |
| | auto | 0.2 | 7.0 | - | - | 0.987 |

Datasets: SHARE-seq brain (3293 cells, 19 types) and skin (34774 cells, 23 types), BMMC multiome
(69249 cells, 22 types), brain10k multiome (no labels, sanity check only).

## Reading the numbers

- Against labels, `auto` is worse on SHARE-seq brain, equal on skin, and slightly better on BMMC RNA
  (+0.019) and ATAC (+0.010). On BMMC it picked a different resolution for each seed, so the gain does
  not reproduce.
- The choice depends strongly on the 0.9 threshold, which acts as one more resolution knob. A strict
  threshold favours coarse clusters (SHARE-seq brain: 2 clusters for 19 types at 0.95).
- `auto` takes 2.5-5.6x the time of the default.

## When to use it

Keep 1.0, or choose the resolution from the biology and the marker genes. Use `auto`, or the Explore sweep
in cellStudio, to see how reproducible each resolution is: a resolution whose seed ARI is low gives
clusters that move between runs.
