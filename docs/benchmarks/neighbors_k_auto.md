# Number of neighbours: `-k 15` and `-k auto`

This note covers `-k` of `cellNeighbors` and `cellWNN` (in cellStudio: `graph.n_neighbors`).

## The rule

- Default: `-k 15` non-self neighbours.
- `-k auto`: Scrublet's rule, k = round(0.5 sqrt(n_cells)), at least 5. The tool prints the chosen k.
  For `cellWNN` it also stays below `--n-multineighbors`.

`auto` grows with the dataset: 25 neighbours for 2442 cells, 132 for 69249 cells.

## Results

Exact kNN graph, Leiden at resolution 1 (mean of 3 seeds). Purity is the fraction of a cell's neighbours
with the same cell-type label; macro purity averages over labels, so rare types count as much as common ones.

| Dataset | auto k | Purity 15 / auto | Macro purity 15 / auto | ARI 15 / auto | Clusters 15 / auto |
|---|---|---|---|---|---|
| BMMC RNA | 132 | 0.798 / 0.668 | 0.778 / 0.576 | 0.198 / 0.208 | 62.7 / 43.7 |
| BMMC WNN | 91 | 0.903 / 0.851 | 0.851 / 0.702 | 0.289 / 0.289 | 50.0 / 41.3 |
| brain10k RNA | 45 | 0.973 / 0.967 | 0.757 / 0.697 | 0.232 / 0.244 | 28.3 / 24.7 |
| brain10k ATAC | 45 | 0.962 / 0.957 | 0.687 / 0.651 | 0.229 / 0.247 | 19.3 / 16.3 |
| brain10k WNN | 45 | 0.974 / 0.969 | 0.764 / 0.699 | 0.221 / 0.278 | 30.7 / 18.7 |
| SHARE-seq brain ATAC | 25 | 0.280 / 0.267 | 0.230 / 0.217 | 0.242 / 0.244 | 6.3 / 5.7 |
| SHARE-seq skin ATAC | 93 | 0.584 / 0.554 | 0.507 / 0.450 | 0.347 / 0.341 | 14.3 / 14.0 |

Datasets: BMMC multiome (69249 cells, 22 types), brain10k (8266 cells with a confident Azimuth label,
8 types), SHARE-seq brain (2442 cells, 19 types) and skin (34774 cells, 23 types). BMMC ATAC was also run
but its embedding does not separate cell types (ARI about 0.03 at every k), so it says nothing about k.

## Reading the numbers

- Purity falls as k grows on every dataset. `auto` loses 0.005-0.13 purity and 0.04-0.21 macro purity
  against k = 15. A large k mixes rare types into their large neighbours.
- Leiden ARI barely moves (-0.005 to +0.06). Most of the change comes from the cluster count: at a fixed
  resolution a larger k gives fewer clusters.
- Seed stability of Leiden shows no trend.
- The graph step was slower with `auto` on four of eight datasets (17-50 %).

## When to change k

Keep 15 for most data. Try `-k auto` when you want a smoother graph with fewer, coarser clusters and can
accept the loss of rare types. A k of 30-50 is a middle ground: its ARI was within 0.01 of the best k on
6 of 8 datasets.
