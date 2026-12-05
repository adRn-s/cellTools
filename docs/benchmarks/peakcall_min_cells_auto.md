# scPeakCall `--min-cells`: fixed 50 against `auto`

`scPeakCall` skips clusters with fewer than `--min-cells` cells (default 50). `--min-cells auto[:FRAGMENTS]` replaces the cell count by the quantity MACS3 actually
depends on, the depth of the cluster's pseudobulk: a cluster is called when it has at least FRAGMENTS fragments (default 90 per Mb of `--chrom-sizes`, 245,297 for the
mm10 sizes used here, 22,406 for chr1 of hg38 alone) and at least 10 cells. The rule is applied after the single fragment pass, so `auto` costs no extra read of the
file. stderr names the rule, the smallest kept cluster and every skipped cluster with its cells and fragments. The default stays 50.

**Result.** On deep 10x data `auto` and 50 give the same union (SHARE-seq skin, 10x brain ATAC clusters: byte-identical `union.bed`) at the same runtime. It matters in
two cases: shallow clusters (SHARE-seq brain: 8 of 19 clusters skipped, union precision 0.631 to 0.661, recall 0.197 to 0.178) and small but deep clusters that a cell
count drops (10x brain Azimuth labels: a 33-cell cluster with 86k chr1 fragments is called and its top peaks are 0.964 precise). The gain is modest, so the default is not
changed; `auto` is the value to use when cluster depth varies.

## Data and method

All runs: `scPeakCall-rs -p 4`, MACS3 3.1.0 (conda env `macs3`), `--width 501`, `--q 0.05`, on a loaded shared server (runtimes are indicative). Per-cell depth differs
by 7-12x between 10x and SHARE-seq (about 14-25k genome-wide fragments per cell against 2k), which is the point.

| set | fragments | labels | clusters (cells) | reference peaks |
|---|---|---|---|---|
| brain10k (10x GEM-X multiome, hg38) | chr1 slice of the 10,261 cells, 24.3M | 10x `peaks_graphclust` (14); Azimuth coarse cell type (24, 12 with >= 10 cells) | 164-1,598; Azimuth 1-5,644 | 10x `atac_peaks.bed` |
| SHARE-seq brain (mm10) | whole genome, 8.2M fragments after deduplication | `GSM4156599_brain_celltype` (19) | 51-591 | `GSM4156599_brain.peaks.bed.gz` |
| SHARE-seq skin (mm10) | chr1, 13.2M fragments after deduplication | `GSM4156597_skin_celltype` (23) | 163-7,787 | `GSM4156597_skin...peaks.bed.gz` |

- The full-genome brain10k run (261M fragments) needed hours per run on the loaded server, so brain10k and skin use chr1 only (`--chrom-sizes` = chr1; the `auto`
  depth scales to 22,406 and 17,592 fragments). SHARE-seq brain is whole genome.
- **SHARE-seq fragment files list every fragment twice** (brain chr1: 1,914,766 lines, 957,337 unique; `data/README.md` said only the first lines). On the raw files
  MACS3 called 3.96M peaks and a 1.6M-window union from 19 clusters (peaks per cluster fall as depth rises: noise). All SHARE-seq numbers here use files deduplicated with
  `sort -u`.
- Barcodes: SHARE-seq fragments use commas, the label tables dots; the celltype table's `atac.bc` matches the fragments after turning the dots between rounds into commas.
- haec lane 3 and dogma have no cell-type labels and were not used; brain10k, SHARE-seq brain and skin cover the depth range.
- Reference peaks are peaks called by the dataset's authors / 10x on all cells, so they are not an independent truth and cluster-specific peaks of rare clusters can
  be missing from them. *Precision* = union windows that overlap a reference peak; *recall* = reference peaks overlapped by a union window (cut to the chromosomes of the run).
  *Top-1000 precision* = share of a cluster's 1000 most significant summits inside a reference peak.

## Depth: when does MACS3 give stable peaks

`peakcall_depth.py` subsamples n cells of one cluster (3 seeds, chr1, the scPeakCall MACS3 settings) and compares with the full cluster (`recall` of its top-1000
windows) and between two disjoint subsamples (`replicate Jaccard`). Full table: `peakcall_min_cells_depth.tsv`.

| set | cells | chr1 fragments | genome-wide equivalent | peaks | recall of full top-1000 | replicate Jaccard | top-1000 precision |
|---|---|---|---|---|---|---|---|
| brain10k cluster 1 | 10 | 13,196 | 0.14M | 748 | 0.44 | 0.20 | 0.85 |
| | 20 | 26,723 | 0.29M | 1,605 | 0.75 | 0.29 | 0.94 |
| | 30 | 46,123 | 0.50M | 2,353 | 0.91 | 0.33 | 0.98 |
| | 50 | 70,642 | 0.76M | 3,362 | 0.98 | 0.34 | 0.99 |
| | 100 | 131,671 | 1.4M | 3,274 | 1.00 | 0.54 | 1.00 |
| | 300 | 390,772 | 4.2M | 5,034 | 1.00 | 0.64 | 1.00 |
| SHARE-seq IN01 | 50 | 7,841 | 0.10M | 128 | 0.07 | 0.06 | 0.72 |
| | 100 | 14,895 | 0.18M | 452 | 0.23 | 0.09 | 0.63 |
| | 200 | 31,143 | 0.38M | 1,154 | 0.50 | 0.15 | 0.62 |
| | 295 | 46,390 | 0.57M | 1,972 | 0.73 | 0.16 | 0.75 |

Peak lists keep growing with depth and replicate Jaccard does not plateau (it rises from 0.34 to 0.70 on 10x), so there is no depth at which peaks are "stable"
in an absolute sense. What does change sharply is whether the strong peaks are found and are real: on 10x brain, top-1000 recall passes 0.9 and precision 0.98 at about
0.5M fragments (30 cells here), and both are poor below 0.3M. SHARE-seq IN01 is much sparser per cell (about 2k fragments per cell against 14-25k) and needs
several times the cells for the same depth. The genome-wide equivalent is chr1 divided by the chr1 share (0.082 in SHARE-seq brain, 0.093 in the 10x slice). The cell count
for a given depth is therefore a property of the library, not a constant: 30 cells are enough on 10x brain, 300 are not on SHARE-seq. This is why the rule is on fragments.
(The top-1000 precision of subsamples is taken inside chr1, where 1000 peaks are a large part of the list, so it is lower than the genome-wide per-cluster values below.)

## Per-cluster peak quality against depth (SHARE-seq brain, 50-cell run, whole genome)

Genome-wide top-1000 precision of each cluster's own MACS3 peaks (`peakcall_cluster_quality.py`; the reference covers 7.9% of the genome, so 0.08 is chance):

| cluster | cells | fragments | peaks | top-1000 precision |
|---|---|---|---|---|
| IN05 | 51 | 122,246 | 2,774 | 0.689 |
| IN04 | 66 | 124,158 | 2,634 | 0.790 |
| NSC | 106 | 144,137 | 4,180 | 0.903 |
| EN08 | 79 | 154,389 | 3,565 | 0.830 |
| EN07 | 93 | 185,129 | 8,255 | 0.924 |
| EN09 | 67 | 193,321 | 3,240 | 0.671 |
| OG1 | 130 | 231,521 | 9,791 | 0.954 |
| IN03 | 113 | 231,950 | 7,932 | 0.926 |
| EN04 | 216 | 339,867 | 15,608 | 0.974 |
| EN03 | 235 | 366,499 | 16,329 | 0.959 |
| A1.E1 | 137 | 368,795 | 14,566 | 0.959 |
| EN05 | 191 | 398,470 | 17,481 | 0.982 |
| EN02 | 239 | 403,135 | 17,598 | 0.975 |
| EN06 | 132 | 442,407 | 20,624 | 0.978 |
| EN01 | 327 | 463,490 | 31,174 | 0.980 |
| IN02 | 182 | 608,025 | 25,088 | 0.954 |
| P1 | 153 | 920,065 | 13,890 | 0.956 |
| IN01 | 591 | 1,192,119 | 20,107 | 0.974 |
| MX | 185 | 1,292,020 | 20,871 | 0.967 |

Above about 230k fragments every cluster has precision >= 0.926 (median 0.97); below it five of six clusters are under 0.92 and three are at 0.67-0.79. Within this set depth
tracks cell count (1.8-3.6k fragments per cell, P1 and MX 6-7k), and 50 cells are only 120-190k fragments (IN05, 51 cells: 0.689). On 10x brain 50 cells hold 0.76M fragments,
so the same cell count means a 4-6x different depth between the two technologies; the fragment rule is the same on both. SHARE-seq skin (23 clusters, 62k
chr1 fragments or more, 163 cells or more) has top-1000 precision 0.91-0.98 in every cluster and 10x brain Azimuth 0.96-1.00, so neither has anything to skip. The default
depth of 90 per Mb is this knee (245k for mm10; on 10x brain 0.3M gave top-1000 precision 0.94, 0.5M 0.98).

## 50 against auto

`peakcall_min_cells_runs.tsv`, timing in `peakcall_min_cells_timing.tsv`. A = `--min-cells 50`, B = `--min-cells auto`. Union Jaccard counts a 501 bp window as shared when it
overlaps one of the other set.

| set | clusters A / B | union windows A / B | union Jaccard | precision A / B | recall A / B | seconds A / B | max RSS GB |
|---|---|---|---|---|---|---|---|
| brain10k chr1, graph clusters | 14 / 14 | 32,154 / 32,154 | 1.000 | 0.430 / 0.430 | 0.976 / 0.976 | 281 / 284 | 0.64 |
| brain10k chr1, Azimuth coarse | 10 / 11 | 29,697 / 30,979 | 0.959 | 0.457 / 0.440 | 0.975 / 0.975 | 233 / 231 | 1.33 |
| SHARE-seq brain, whole genome | 19 / 11 | 128,026 / 110,848 | 0.866 | 0.631 / 0.661 | 0.197 / 0.178 | 109 / 97 | 0.14 |
| SHARE-seq skin chr1 | 23 / 23 | 23,599 / 23,599 | 1.000 | 0.696 / 0.696 | 0.772 / 0.772 | 168 / 161 | 0.41 |

- 10x graph clusters and skin: nothing is skipped by either rule, outputs identical.
- Azimuth: 50 skips 14 clusters (1-33 cells), `auto` skips 13 (the 12-cell B cell cluster has only 15k chr1 fragments; "Epithelial cell of eye", 33 cells, 86k fragments,
  is called: 1,303 union windows, 4.2% of the union, top-1000 precision 0.964). Precision against the whole-brain 10x peaks drops 0.017 because a rare cell type's peaks are
  mostly absent from that reference, recall is the same.
- SHARE-seq brain: `auto` skips EN07, EN08, EN09, IN03, IN04, IN05, NSC and OG1 (122k-232k fragments each, 8 of 19 clusters, 21% of cells). The union loses 17k windows from
  those clusters; precision +0.030, recall -0.019, and 11% less runtime (fewer MACS3 runs).
- Runtime is the fragment pass plus MACS3; the depth check adds nothing measurable.

### Choice of the depth on SHARE-seq brain

| depth | clusters kept | union windows | precision | recall |
|---|---|---|---|---|
| 50 cells (no depth rule) | 19 | 128,026 | 0.631 | 0.197 |
| 245k (default `auto`) | 11 | 110,848 | 0.661 | 0.178 |
| 500k | 4 | 48,862 | 0.721 | 0.087 |
| 1M | 2 | 28,725 | 0.868 | 0.062 |

A deeper cut buys precision with much more recall: 1M keeps 2 of 19 cell types. The default is the knee of the per-cluster table above; use `auto:N` for a stricter set.

## Caveats

- A fraction-of-cells rule (e.g. 1% of the cells with a floor and ceiling) was not run. Depth per cell differs by 7-12x between 10x and SHARE-seq, so one fraction cannot
  mean the same depth on both; a depth rule can, and it needs no extra pass over the fragments. Within SHARE-seq brain a cell count of about 100 would separate the
  noisy clusters about as well as 245k fragments does.
- One-chromosome runs for brain10k and skin; the depth default scales with `--chrom-sizes`, which was checked only on these (22,406 and 17,592 fragments) and the 2.73 Gb mm10 set.
- The reference peaks come from the same cells (not independent) and are at most a proxy for "real" peaks; recall against them is low on SHARE-seq because the reference
  has 428k peaks from 3,293 cells. No marker-peak (cluster-specific) recovery was scored.
- The depth curves use chr1 only and a handful of seeds; the SHARE-seq IN01 curve never reaches the plateau of the 10x one.
- The default depth is a judgement at the knee of one dataset's per-cluster precision (SHARE-seq brain) and one 10x depth curve, not a fitted optimum.
- Runtimes come from a shared server with load 10-50.

## Reproduce

```
python docs/benchmarks/peakcall_depth.py FRAGMENTS CLUSTERS.tsv CLUSTER chr1 OUT.tsv --chrom-sizes SIZES --reference PEAKS.bed
scPeakCall-rs --fragments F --clusters C.tsv --chrom-sizes SIZES --macs3 macs3 --outdir OUT --min-cells 50 -p 4   # and --min-cells auto
python docs/benchmarks/peakcall_compare.py LABEL OUT_50 OUT_AUTO --reference PEAKS.bed --seconds A B --header
python docs/benchmarks/peakcall_cluster_quality.py OUT_50 PEAKS.bed GENOME_BP
```

Deduplicate SHARE-seq first: `zcat X.atac.fragments.bed.gz | sort -u | gzip > X.dedup.bed.gz`.
