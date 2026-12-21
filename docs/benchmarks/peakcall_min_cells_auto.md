# cellPeakCall-atac: minimum cluster size

`cellPeakCall-atac` calls peaks with MACS3 on each cluster and skips clusters that are too small. This note helps you choose `--min-cells`.

## What the rule does

- `--min-cells N` (default 50) skips clusters with fewer than N cells.
- `--min-cells auto[:FRAGMENTS]` keeps a cluster when its pseudobulk has at least FRAGMENTS fragments and at least 10 cells. The default is 90 fragments per Mb of `--chrom-sizes`: about 245,000 for mm10 and 280,000 for hg38.
- stderr names the rule, the smallest kept cluster and every skipped cluster with its cells and fragments. The check costs no extra time.

MACS3 peak quality follows the depth of the pseudobulk, not the number of cells. Depth per cell differs by 7-12x between technologies: about 14-25k fragments per cell on 10x brain against about 2k on SHARE-seq. So 50 cells are about 0.76M fragments on 10x brain but only 120-190k on SHARE-seq brain.
On SHARE-seq brain, every cluster above about 230k fragments had at least 0.926 of its top 1000 peaks inside the published peaks. Below that, five of six clusters were under 0.92. The default depth sits at this knee.

## When to change it

Keep 50 for deep data with large clusters: there both rules give the same peaks. Use `auto` when cluster depth varies a lot, for shallow libraries, or when you want to keep small but deep clusters. Use `auto:N` with a larger N for a stricter, smaller peak set.

## Results

Precision is the share of union windows that overlap a reference peak. Recall is the share of reference peaks that a union window overlaps. The reference peaks come from the same cells (10x or the authors), so they are a proxy, not a truth.

| dataset | clusters 50 / auto | union windows 50 / auto | precision 50 / auto | recall 50 / auto |
|---|---|---|---|---|
| brain10k chr1, graph clusters | 14 / 14 | 32,154 / 32,154 | 0.430 / 0.430 | 0.976 / 0.976 |
| brain10k chr1, Azimuth labels | 10 / 11 | 29,697 / 30,979 | 0.457 / 0.440 | 0.975 / 0.975 |
| SHARE-seq brain, whole genome | 19 / 11 | 128,026 / 110,848 | 0.631 / 0.661 | 0.197 / 0.178 |
| SHARE-seq skin chr1 | 23 / 23 | 23,599 / 23,599 | 0.696 / 0.696 | 0.772 / 0.772 |

- brain10k graph clusters and SHARE-seq skin: the union is identical.
- brain10k Azimuth labels: `auto` calls a 33-cell cluster with 86k chr1 fragments that 50 drops. 0.964 of its top 1000 peaks are in the reference. Precision falls by 0.017 because the whole-brain reference misses most peaks of this rare cell type.
- SHARE-seq brain: `auto` skips 8 of 19 clusters (122k-232k fragments each, 21% of the cells). Precision rises by 0.030 and recall falls by 0.019.

A stricter depth on SHARE-seq brain trades recall for precision:

| depth | clusters kept | union windows | precision | recall |
|---|---|---|---|---|
| 50 cells | 19 | 128,026 | 0.631 | 0.197 |
| 245k (`auto`) | 11 | 110,848 | 0.661 | 0.178 |
| 500k | 4 | 48,862 | 0.721 | 0.087 |
| 1M | 2 | 28,725 | 0.868 | 0.062 |

## Datasets

brain10k (10x GEM-X multiome, hg38, chr1 only), SHARE-seq mouse brain (whole genome) and SHARE-seq mouse skin (chr1 only), with 10x graph clusters, Azimuth labels or the published cell types. MACS3 with `--width 501` and `--q 0.05`.

The public SHARE-seq fragment files list every fragment twice. Remove the duplicates before peak calling, for example with `sort -u`, or MACS3 calls millions of noise peaks.
