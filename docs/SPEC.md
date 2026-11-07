# cellTools spec

Status: living document. Update in the same commit as any behaviour change.

## Goal

deepTools-style, fast, composable CLI tools for single-cell chromatin and multiome data.
scATAC first, then multiome (ATAC + RNA). Output must load in the scverse
ecosystem (Scanpy, SnapATAC2, Muon) without conversion.

## Non-goals

Peak calling, doublet detection, RNA quantification.
SnapATAC2, ArchR, Signac and CellRanger-ARC do these. We consume their
outputs (cluster labels, peaks, shared barcodes).
Clustering, UMAP and neighbour graphs ARE in scope (Rust subcommands).

## Why a separate repo, not a deepTools fork

deepTools assumes one BAM = one sample; the core object is bins x samples.
Single cell is one file with thousands of cells keyed by barcode (BAM `CB`
tag, or column 4 of a 10x `fragments.tsv.gz`); the core object is a sparse
cells x bins matrix. `multiBamSummary`, `plotCorrelation`, `plotPCA` and
`plotFingerprint` do not apply. `bamCoverage`, `bigwigCompare`,
`computeMatrix`, `plotHeatmap` and `plotProfile` work unchanged on per-cluster
(pseudobulk) files, which `scSplit` produces.

## Inputs

| Input | Notes |
|---|---|
| 10x `fragments.tsv.gz` + `.tbi` | barcode in column 4; extra columns kept where tools copy lines |
| BAM + barcode tag (default `CB`) | coordinate-sorted for indexed output |
| `barcode<TAB>cluster` TSV | no header; exact-string barcode match, no suffix normalisation |
| Peaks / TSS / bins | Peaks: BED. TSS: GTF or BED (by extension), for both `scCountMatrix` and `scQC`. Bins: `--bins N`. |
| 10x `filtered_feature_bc_matrix.h5` | RNA counts for `scRNA` (Gene Expression features only) |
| `chrom.sizes` TSV | chrom\tlength, required for tiling and TSS windows |

## Output format

Native: AnnData on-disk spec in a Zarr store (v3, `anndata-zarr` 0.2.0). Export: `.h5ad`. Multiome:
MuData with `atac` and `rna` modalities. HDF5 is not the working format
(no concurrent writes). 10x mtx is lossy and not supported.
SnapATAC2 2.10.0 cannot read the Zarr store (HDF5 only); use `.h5ad` export for it.
Readers need a Zarr-v3-capable `anndata` (0.13.4 tested; 0.10.9 fails).
Compatibility is a tested requirement, not a goal.

| Slot | Content |
|---|---|
| `X` | CSR, cells x bins/peaks, uint32 counts, row-chunked |
| `obs` | barcode index, n_fragments, TSS enrichment, FRiP, nucleosome signal, cluster, pass_qc, ... |
| `var` | `chr:start-end` index, plus `chrom`, `start`, `end`; for TSS: `gene_name`, `tss`, `strand` |
| `obsm` | `X_pca` (RNA), `X_spectral` (ATAC), `X_umap` (Python), ... |
| `obsp` | `{key}_connectivities`, `{key}_distances` (UMAP fuzzy set + knn distances) |
| `uns` | genome, bin size, source file, tool version, feature_set, ... |

Plain scverse layout only; no custom slots in v1.

## Tools

### scSplit (phase 1, done)

Fragments or BAM + clusters -> one file per cluster. Contract: README and
`scsplit.py` docstring.

```
scSplit -i fragments.tsv.gz -c clusters.tsv -o out/
scSplit -i possorted.bam   -c clusters.tsv -o out/ [--tag CB]
```

| | BAM | Fragments |
|---|---|---|
| Input | any BAM with a barcode tag; streamed once, no index needed | bgzip + tabix (`-p bed`), barcode in column 4 |
| Output | `<cluster>.bam` + `.bai` | `<cluster>.fragments.tsv.gz` + `.tbi` |
| Order | input order kept; outputs are indexed, so input must be coordinate-sorted | input order kept |
| Content | header and reads copied unchanged | lines copied verbatim, extra columns kept |

Behaviour:
- Barcodes not in `clusters.tsv` are dropped. BAM reads without the tag are dropped. No warning.
- Barcodes match as exact strings. `AAAC-1` does not match `AAAC`; normalise first.
- A barcode listed twice keeps its last cluster.
- Existing output files are overwritten silently. Pass `--no-overwrite` to fail instead if any output file already exists.
- Cluster labels become file names (`[A-Za-z0-9._-]` kept, rest `_`). Labels that collide after this (`a/b`, `a_b`) are an error.
- All clusters are written in one pass, so one file handle per cluster stays open.
  The soft `RLIMIT_NOFILE` is raised to the hard limit at startup (no root needed).
  If the hard limit is still too low, the program exits before writing anything.
- Per-cluster record counts go to stderr. Exit code is non-zero only if nothing matched.

### scCountMatrix (phase 2)

```
scCountMatrix -i fragments.tsv.gz -o out.zarr --chrom-sizes sizes.tsv
              (--bins N | --peaks peaks.bed | --tss genes.gtf[.gz]|tss.bed [--tss-feature gene|transcript] [--flank N])
              [--barcodes whitelist.tsv] [--binarize]
              [--standard archr|snapatac2] [--exclude-chr chrM,chrY] [--contigs chr1,chr2,...] [--min-frag-size 10] [--max-frag-size 2000] [-p threads]
scCountMatrix -i possorted.bam -o out.zarr --chrom-sizes sizes.tsv ...
```

- Exactly one feature set: `--bins N` (default 500 when none of the three is given), `--peaks`, or `--tss`.
- `--contigs a,b,...` keeps only those contigs of `--chrom-sizes` (applied after `--exclude-chr`); tiles, peaks and TSS windows on other contigs are dropped. Matching none is an error.
- Rows = barcodes (whitelist if given, else all barcodes seen). Columns = tiles, peaks, or TSS windows.
- Value = number of Tn5 **insertions** (both fragment ends, 2 per fragment) falling in the feature.
  Decided 2026-10-10. See "ArchR as reference" below for the full rule set.
- Parallel by contig; merge to CSR (rows sorted by column); `uint32` values.
- Input: tabix fragments, or a BAM (`-i *.bam`, needs `.bai`). BAM rule = ArchR (see "ArchR as reference"); opt-in `--min-mapq`, `--drop-duplicates`; barcode from `--bam-tag` (default `CB`), not the read name as in ArchR.

**Peaks (`--peaks peaks.bed`).**
- BED3+, 0-based half-open, tab separated. Extra columns ignored. `#`, `track`, `browser` lines and blank lines skipped.
- Columns = peaks in file order. `var` name = `chrom:start-end` using the BED coordinates as written.
- Duplicate `chrom:start-end` names are an error, naming the line.
- Insertion at 1-based position `p` is in peak `(s0, e)` iff `s0 + 1 <= p <= e`.
- Overlapping peaks are allowed. One insertion adds 1 to every peak that contains it (double assignment).
- Peaks on contigs not in `--chrom-sizes` or in `--exclude-chr` are dropped; the count goes to stderr.
- Peaks on a contig absent from the tabix index are kept as empty columns.

**TSS windows (`--tss genes.gtf[.gz] | tss.bed [--tss-feature gene|transcript] [--flank N]`, default flank 2000).**
- Format by extension: `.bed` = BED, anything else = GTF. Gzip (multi-member) accepted for GTF by `.gz` suffix (flate2).
- GTF: reads only `--tss-feature` records (default `gene`; `transcript` gives one column per transcript). TSS = `start` (1-based) for `+`, `end` for `-`. A record without `gene_id` (`transcript_id` for `transcript`) is an error with line number.
- BED: columns chrom, 0-based TSS, optional strand (`+`/`-`, default `+`), optional name (default `chrom:pos`). `gene_name` is empty; `tss` is the 1-based position (`pos+1`). Equivalent to the GTF path when the BED holds the same TSS (tested: identical matrix and `var_names`).
- One column per record, in file order. Window (1-based inclusive) = `[tss - flank, tss + flank]` clipped to `[1, chrom length]`.
- `var` index = `gene_id` (GTF `gene`), `transcript_id` (GTF `transcript`) or the BED name. `var` columns: `gene_name` (empty if absent), `chrom`, `tss`, `strand`.
- Records on excluded or unknown contigs are dropped; the count goes to stderr.
- Windows from different records may overlap; an insertion counts for each record whose window contains it.
- Default record type differs between tools: `scCountMatrix` uses `gene` (ArchR-style), `scQC` uses `transcript` (SnapATAC2). Pass `--tss-feature` to both to use the same sites.

**`uns` keys written.** `feature_set` (`tiles`|`peaks`|`tss`), `tile_size` (tiles only), `flank` (tss only),
`features_file` (peaks and tss), `binarized`, `standard`, `source`, `tool`, `tool_version`.

**`--standard archr|snapatac2` (tiles, peaks, TSS windows; fragments input only, not BAM; default `archr`).** `snapatac2` reproduces `snap.pp.add_tile_matrix(counting_strategy="paired-insertion")`:
- tile of a 1-based base `p` is `(p-1) // bin`; a fragment adds 1 to each distinct tile its two ends fall in (same tile = 1, not 2); `ceil(len/bin)` tiles per contig.
- defaults change to no fragment-size filter and `--exclude-chr chrM,chrY,M,Y`. Explicit `--min-frag-size`, `--max-frag-size`, `--exclude-chr` still win.
- `--peaks`, `--tss` or BAM input with `snapatac2` is an error (no SnapATAC2 rule was compared for them).
- Gate: `test_snapatac2_tiles_match`, entry-for-entry equal to SnapATAC2 v2.10.0 on the chr21 slice (2707 cells, 93,420 tiles). `archr` stays default because the Phase 2 gate depends on it.

### scQC (phase 3)

```
scQC -i atac.zarr -f fragments.tsv.gz [-p peaks.bed] [-t tss.bed]
```

Writes into `obs` of the Zarr store in place. Fragments: bgzip + tabix, 10x layout
(chrom, start, end, barcode, count). Barcodes absent from the fragments get 0. Formulas as implemented
in `rust/src/qc.rs` (`scQC-rs`; `scqc.py` merges its TSV into `obs`):

| `obs` column | Definition |
|---|---|
| `n_fragments` | Fragment rows per barcode (the `count` column is not expanded). |
| `mean_fragment_length`, `median_fragment_length` | Over `end - start` of those rows. |
| `nucleosome_ratio` | rows with length in [127, 167] / rows with length < 127; 0 if no short rows. |
| `FRiP` | Tn5 insertions (0-based `start` and `end - 1`, 2 per fragment; `count` ignored) in merged peaks / total insertions. 0.0 without `-p`. Matches `snap.metrics.frip(count_as_insertion=True)`. |
| `TSS_enrichment` | Per-base profile over `[tss-2000, tss+2000]` summed across all TSS (strand-mirrored for `-`; `count` ignored); value = mean of the 11 bases around the TSS / (mean of the outer 100 bases on each side + 0.1). `-t` takes a GTF (`.gtf`/`.gff`, `.gz` ok; `--tss-feature transcript` default, or `gene`; TSS = `start-1` for `+`, `end-1` for `-`) or a BED (chrom, 0-based TSS, optional strand `+`/`-`, default `+`); format chosen by extension. Identical (chrom, TSS, strand) entries collapse to one. 0 without `-t`. |

Validation (gate tests, chr21 slice of PBMC 3k, SnapATAC2 v2.10.0): `FRiP` vs `snap.metrics.frip` and `TSS_enrichment` vs `snap.metrics.tsse` (TSS from GENCODE v32 `transcript` records, 0-based `start-1` for `+`, `end-1` for `-`) hold per-cell correlation >= 0.99 and median ratio within [0.98, 1.02]. A brute-force reference test checks both on synthetic data (overlapping peaks and TSS, both strands, duplicate TSS, `count` > 1).

Known deviations:
- `n_fragments` counts rows, not expanded by `count`. This matches SnapATAC2.
- `count` is ignored in FRiP and TSS_enrichment (SnapATAC2 rule). An earlier version weighted by `count`; on the PBMC slice 38% of rows have `count` > 1 and that gave FRiP correlation 0.955.
- Not ArchR: ArchR's TSS enrichment uses its own window and flank settings and was not run. No ArchR comparison exists [UNVERIFIED].

### scMuData (phase 4)

```
scMuData -a atac.zarr -r rna.h5ad -o out.h5mu [--join inner|outer]
```

- `mdata.mod["atac"]`, `mdata.mod["rna"]`; rows aligned to one sorted barcode list.
- `inner` (default): barcodes in both. `outer`: union; a barcode missing from a modality becomes an
  all-zero row with empty `obs`.
- `mdata.uns["barcode_summary"]` = `atac_total`, `rna_total`, `both`, `atac_only`, `rna_only`, `join`.
- RNA counts come from CellRanger-ARC output (convert `.h5` to `.h5ad` first), not computed here.
- Barcodes match as exact strings; both modalities must use the same suffix (`-1`).

### scRNA (phase 5)

```
scRNA -i filtered_feature_bc_matrix.h5 -o rna.zarr
      [--min-genes 200] [--max-pct-mt 20] [--mt-prefix MT-]
      [--min-cells 3] [--target-sum 1e4] [--n-hvg 2000]
      [--n-pcs 50] [--scale-max 10] [--seed 0] [-p threads]
```

Pipeline:
1. Keep `feature_type == "Gene Expression"`.
2. Per-cell `total_counts`, `n_genes_by_counts`, `pct_counts_mt`. Filter cells with `n_genes ≥ min_genes` and `pct_mt < max_pct_mt`, then genes with `n_cells ≥ min_cells` (same order as scanpy).
3. Write raw counts to `layers/counts`.
4. Normalize: `X = log1p(counts / total * target_sum)`.
5. HVG `seurat_v3` on counts (port of scanpy `_highly_variable_genes_seurat_v3`): per-gene mean/var; loess fit of log10(var) on log10(mean) with span 0.3, degree 2; clip counts at mean + sqrt(N)·sd_expected; normalized variance; rank by it.
6. Scale: zero mean, unit variance, clip at `scale_max` (10).
7. PCA: randomized SVD via `faer`, `n_pcs` components.

Output: Zarr with `X` (scaled counts), `layers/counts`, `obs/total_counts`, `n_genes_by_counts`, `pct_counts_mt`, `pass_qc`, `var/highly_variable`, `highly_variable_rank`, `means`, `variances`, `variances_norm`, `obsm/X_pca`, `uns/pca_variance_ratio`, `pca_components`.
Gate on brain10k: 10,045 cells, 32,847 genes, 2000 HVG (2000/2000 overlap with scanpy), PC |corr| ≥ 0.99.

### scSpectral (phase 5)

```
scSpectral -i atac.zarr
           [--min-fragments 1000] [--min-tsse 5]
           [--n-features 100000] [--filter-quantile 0.005]
           [--n-comps 30] [--seed 0] [-p threads]
```

Input: tile matrix Zarr (from `scCountMatrix --bins 5000 --standard snapatac2` recommended).
Pipeline:
1. Write `obs/pass_qc` using scQC's `n_fragments` and `TSS_enrichment` columns.
2. Feature selection (matching `snapatac2.select_features` max_iter=1): per tile, total fragment count (sum of matrix values, snapatac2's `var['count']`, NOT the number of non-zero cells) over passing cells; drop zero-count tiles; drop lowest/highest 0.5% quantiles; take top `n_features` by count. Write `var/selected`. Ranking by cell count instead gave a feature set with Jaccard 0.936 against SnapATAC2's and shifted the tail eigenvectors.
3. Cosine spectral embedding (ported from SnapATAC2): idf → weight → row L2 → degree → sqrt(d_inv) scaling.
4. Eigensolve with seeded randomized block subspace iteration on the operator `v ↦ Y(Yᵀv) − D∘v`. Block size `n_comps+20`, 30 power iterations, then Rayleigh–Ritz with `faer` symmetric eigen on the small projected matrix.
5. Order eigenpairs by `|eval|` (scipy `eigsh(which='LM')`), keep the top `n_comps`, then apply the `weighted_by_sd` rule (drop eval<=0, multiply by sqrt(eval)). Negative eigenvalues among the top `n_comps` reduce the output width, as in SnapATAC2 (brain10k: 27 components).

Output: `obsm/X_spectral` (passing cells only; failed cells get NaN rows), `uns/spectral_eigenvalue`, `<zarr>.spectral.tsv` (per-component eigenvalue and gap).
Gate on brain10k: 27 components, per-component |corr| = 1.0 against SnapATAC2 on all of them, canonical correlation 1.0, exact-kNN overlap on the embedding 0.985 (per-component correlation alone is not a valid gate: eigenvalues 9-27 are nearly degenerate, so only the subspace is stable).

### scNeighbors (phase 5)

```
scNeighbors -i data.zarr --use-rep X_pca|X_spectral
            [--n-dims N] [-k 15] [--method exact|hnsw]
            [--hnsw-m 16] [--hnsw-ef-construction 200] [--hnsw-ef-search 64]
            [--weights umap|binary] [--key neighbors]
            [--compare-exact] [--seed 0]
```

Computes kNN on the chosen `obsm` embedding (first `n_dims` columns; default all). Rows with NaN are skipped.
Writes `obsp/{key}_connectivities` (UMAP fuzzy simplicial set, scanpy layout) and `obsp/{key}_distances` (scanpy layout: directed kNN, k+1 stored entries per row with self at 0 then the k neighbours, real euclidean distances, columns sorted; not symmetrised, not binary).
`--method hnsw` uses `hnsw_rs` (L2 distance; query k+1 and drop self). `--compare-exact` runs both and prints recall@k (mean and per-cell).
Gate: exact → 3 clusters on 3 Gaussian blobs; HNSW recall ≥ 0.98; UMAP connectivities symmetric, values in (0,1].

### scWNN (phase 5)

```
scWNN -i atac.zarr -r rna.zarr -o out.zarr
      [--atac-key neighbors] [--rna-key neighbors]
      [--out-key wnn] [--seed 0]
```

muon WNN port for two AnnData stores: shared barcodes, per-modality kNN weights, merged `wnn_connectivities`.
Writes `obs/wnn_weight_atac`, `wnn_weight_rna`; `obsp/{out_key}_connectivities`, `obsp/{out_key}_distances`.
Gate: weights corr 0.94 and edge Jaccard 0.86 vs muon on synthetic two-modality data (bandwidth uses a seeded random sample; muon's NN-descent bandwidth is not reproducible). On brain10k (9509 cells) ours vs muon gives weight corr 0.935 and edge Jaccard 0.858, inside muon's own seed-to-seed noise (muon seed 42 vs seeds 1 and 2: weight corr 0.942 and 0.947, edge Jaccard 0.843 and 0.849). Gate against that floor, not against exact equality.

### scCluster (phase 5)

```
scCluster -i data.zarr --graph neighbors|wnn [--key-added leiden] [--resolution 1.0] [--seed 0] [--restarts 10]
          [--mode flat|hierarchical|sweep] [--quality modularity|cpm]
          [--min-cluster-size 10] [--resolution-min 0.2] [--resolution-max 2.0] [--resolution-step 0.2]
```

Leiden clustering (via the pure-Rust `single-clustering` crate) on any `obsp` graph. Writes `obs/{key_added}` (categorical).
Modes:
- `flat` (default): single Leiden run at `--resolution`.
- `hierarchical`: recursive Leiden on each cluster's subgraph until single cluster or `< --min-cluster-size`. Writes `obs/{key_added}` and `uns/{key_added}_hierarchy` (JSON tree with parent/children/leaf clusters and sizes).
- `sweep`: runs Leiden across resolution range (`--resolution-min` to `--resolution-max` step `--resolution-step`), prints TSV to stdout: `resolution<TAB>n_clusters<TAB>modularity` for elbow/autoselect.
Quality types: `modularity` (RB configuration model, resolution 1 = Newman-Girvan modularity) and `cpm` (Constant Potts Model). Default `modularity`. `rber`, `significance` and `surprise` are not supported by `single-clustering` and are rejected with an error.
`--restarts N` (default 10): Leiden runs with seeds `seed..seed+N-1` (parallel, each 10 passes); the labelling with the highest modularity is kept, ties go to the lowest seed. Applies to every mode (each hierarchical subgraph and each sweep resolution). `--restarts 1` is a single seeded run.
Why restarts and why `single-clustering`: Leiden labels are only reproducible up to seed noise (brain10k RNA graph, resolution 1, igraph seed-to-seed ARI 0.75). The previous `leiden-rs` crate sat clearly below igraph (mean Q 0.756 vs 0.767, seed-to-seed ARI 0.59, ARI vs scverse 0.62 even with best-of-10); `single-clustering` is at igraph level (mean Q 0.762 to 0.765, best-of-10 ARI vs scverse 0.79). Gates compare against the igraph seed range (10 runs on the same graph): Q no lower than igraph min minus 0.01, ARI vs scverse no lower than igraph min. Never by cluster count or a fixed ARI threshold (`docs/benchmarks/stage_parity.py`).
`--min-cluster-size` (default 10, 0=disable): clusters smaller are labelled `u32::MAX` and excluded from hierarchy/sweep counts.
Gate: flat on two 10-cliques joined by one edge → exactly 2 clusters.

### scEval (phase 5)

```
scEval -i data.zarr --labels leiden [--use-rep X_pca|X_spectral|X_umap] [--n-dims N]
       [--reference ref_col] [--metrics silhouette,ari,nmi,modularity,db,ch] [--graph neighbors_connectivities]
       [-o eval.tsv]
```

Metrics (comma-separated):
- `silhouette`: mean silhouette on `obsm` embedding (euclidean, sklearn-compatible). Needs `--use-rep`.
- `ari`, `nmi`: vs `--reference` obs column (requires reference).
- `modularity`: Newman-Girvan on `obsp` graph (weights from connectivities). Needs `--graph`.
- `db`: Davies-Bouldin index (lower = better). Needs `--use-rep`.
- `ch`: Calinski-Harabasz index (higher = better). Needs `--use-rep`.
Output: TSV `metric<TAB>value<TAB>note` to stdout or `-o` file. Rejects single-cluster input with error.
Gate: ARI=1.0 and silhouette > 0.5 on 3-blob toy (matches sklearn).

### scAlignmentSieve (phase 6)

```
scAlignmentSieve -i in.bam -o out.bam -c clusters.tsv
                 [--tag CB] [--min-mapq 30] [--sam-flag-filter 0x900]
                 [--frag-len-min 10] [--frag-len-max 2000] [--blacklist blacklist.bed]
                 [--offset] [--extend-reads] [--extend-reads-len 200] [--center-reads]
                 [-p threads]
```

Barcode-aware BAM filter using deepTools' `Alignmentfilters` and `filehandler::read_bedfile`.
Filters: MAPQ, SAM flags (default 0x900 = UNMAP|SECONDARY|SUPPLEMENTARY), fragment length, blacklist, barcode whitelist (from `clusters.tsv`).
`--offset`: ATAC-style shift via hp `alignmentsieve::apply_shift` (keeps SEQ/QUAL/aux tags, walks CIGAR, returns `Result<_, ShiftRefusal>`). Differs from Python `alignmentSieve --ATACshift`: reverse-strand ends differ on clipped reads (Python rewrites, Rust keeps original CIGAR/SEQ); Rust keeps CB tag; left-extension reads dropped and counted. Documented, kept on purpose.
`--extend-reads` / `--extend-reads-len` / `--center-reads`: place record at fragment window (CIGAR M=read_len, SEQ/QUAL unchanged). 4 unit tests + 20,000-read check pass.

### scFragCoverage (phase 6)

```
scFragCoverage -i fragments.tsv.gz -o out.bw|bg
               --chrom-sizes sizes.tsv [--bin-size 50]
               [--norm cpm|rpm|none] [--barcodes whitelist.tsv]
               [-p threads]
```

Per-cluster coverage from fragments. Reuses hp `normalization::scale_factor` and `filehandler::write_covfile` with a native fragment-to-bin accumulator (hp `covcalc::bam_pileup` is BAM-only and not used). Formats: bigWig, bedGraph. Normalisation: CPM, RPKM, None.

### scGeneMatrix (phase 6)

```
scGeneMatrix -i fragments.tsv.gz -o out.zarr --chrom-sizes sizes.tsv --genes genes.gtf[.gz]
            [--upstream 2000] [--downstream 0] [--exclude-gene-body] [--id-type gene|transcript] [-p threads]
```

Gene activity matrix from fragments + GTF. Counts Tn5 insertions (both ends) in gene windows.
Gene window per strand: `+` strand `[start - upstream, end + downstream]`, `-` strand `[start - downstream, end + upstream]`, clipped to chromosome bounds. `--exclude-gene-body` splits the window into promoter and downstream regions (excludes gene body).
`--id-type gene` (default) uses GTF `gene` records with `gene_id`; `transcript` uses `transcript` records with `transcript_id`.
Overlapping gene windows: one insertion counts in each containing window (double assignment, like peaks).
Parallel by contig; CSR uint32 merge.
Output: Zarr with `X` (cells x genes), `obs` barcodes, `var` index = `gene_id` with `gene_name`, `chrom`, `start`, `end`, `strand`; `uns` = `standard` (`snapatac2`), `upstream`, `downstream`, `include_gene_body`, `source`, `tool`, `tool_version`, `feature_set` (`gene`).
Gate: entry-for-entry equality with SnapATAC2 `make_gene_matrix(id_type="gene", upstream=2000, downstream=0, include_gene_body=True)` on PBMC chr21 slice.

### scFragCoverage (phase 6)
## ArchR as reference

**Measured 2026-10-13/14 against ArchR 1.0.3 (R 4.3.3).** `createArrowFiles` on the chr21 slice with offsets 0, no cell filter, `excludeChr = chrM,chrY`. Verified entry for entry (0 differences): `TileMatrix` at 500 bp, raw and binarized (518,778 non-zeros; total 893,214; 2707 cells x 93,420 tiles); peak matrix (raw = ArchR `ceiling = Inf`, `min(ours, 4)` = `ceiling = 4` default, binarized exact); TSS windows `+- 2000` bp (raw and binarized, 872 windows; ArchR sorts features by coordinate, tests match by window); BAM input (raw and binarized, 801,120 non-zeros — ArchR was run with `nChunk = 1`, because with its default chunks a read crossing a chunk border is counted in both chunks). Tests: `tests/test_sccountmatrix_archr*.py`.

Project decision (2026-10-10): where behaviour is a judgement call, follow ArchR and say so in the docs.
Defaults below were read from the ArchR source (`R/CreateArrow.R`, `R/MatrixTiles.R`, master branch,
2026-10-10) and the reference pages for `createArrowFiles` / `addTileMatrix`.

| Rule | ArchR | cellTools |
|---|---|---|
| Counting unit | Tn5 insertions: both fragment ends go into the tile index, `i = c(trunc(start/tileSize), trunc(end/tileSize)) + 1` | same |
| Tile size | `tileSize = 500` | `--bins` default 500 |
| Binarize | `binarize = TRUE` (stored matrix is 0/1) | **deliberate deviation**: default raw counts; `--binarize` flag turns ArchR behaviour on |
| Excluded chromosomes | `excludeChr = c("chrM", "chrY")` | same default |
| Blacklist | tiles overlapping the blacklist are zeroed | `--blacklist` option, same rule |
| Fragment size window | `minFragSize = 10`, `maxFragSize = 2000` | same defaults |
| Tn5 offsets (BAM path) | `offsetPlus = 4`, `offsetMinus = -5`: `start = pos + 4`, `end = pos + abs(isize) - 1 - 5`; plus a hard-coded `end - start >= 10` (width >= 11) on top of `minFragSize` | same, incl. the width rule |
| Tn5 offsets (fragments path) | none: offsets apply to BAM input only and fragment files are assumed already offset (10x standard) | same: no shift on fragments |
| Out-of-range fragments | dropped if `start < 1` or `end > chromLength` | same |
| Cell filters | `minFrags = 1000`, `maxFrags = 1e5`, `minTSS = 4` | QC filters belong to scQC (phase 3), not the count matrix |
| Peak insertion rule | insertion = width-1 range at fragment start and end; `findOverlaps` (closed, inclusive). Peak `(s0, e)` in 0-based half-open BED is 1-based `[s0+1, e]`, so an insertion at `p` is in the peak iff `s0 + 1 <= p <= e` | same |
| Overlapping peaks | `findOverlaps` returns every pair, and each pair adds 1 to that peak's count: one insertion in two peaks counts in both (double assignment) | same: each containing peak gets +1 |
| Strand | `strand(features) <- "*"` before counting: strand ignored | peaks have no strand; TSS uses strand only to choose the TSS position, not to filter |
| Peak count cap | `addPeakMatrix(ceiling = 4)`: counts above 4 are clipped to 4 | **deviation**: no cap. Raw counts stored; `--binarize` is the only transform. Reason: the contract asks for raw insertion counts |
| TSS windows (not in ArchR) | no such feature | **deviation**: plain window `[TSS - flank, TSS + flank]` (default 2000), clipped to the chromosome, by contract; counts verified entry for entry |
| TSS enrichment | `promoterRegion = c(2000, 100)`, `nucLength = 147` | phase 3 (different formula, see scQC) |

**Binarize (decided 2026-10-10, user).** Default `X` = raw insertion counts (`uint32`), which differs from
ArchR's default (binarized 0/1). `--binarize` (off by default) stores 0/1 like ArchR. `uns["binarized"]`
records which was used. Reason: counts lose nothing and can be binarized later in Scanpy; the reverse is impossible.

## Quality requirements

- Every documented behaviour has a test; change behaviour -> change docs in the same commit.
- Outputs verified by loading in Scanpy (and SnapATAC2 for ATAC) in CI.
- Performance target to be set after a baseline on a real dataset (unmeasured).