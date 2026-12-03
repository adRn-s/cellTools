# cellTools

deepTools-style utilities for single-cell data. scATAC first, multiome later.
Native format: AnnData (Zarr), MuData for multiome.

Design notes, test-data notes and release timings (SPEC, DATA, GATE_C) are kept in a separate private docs repo.
Tutorial: [`docs/tutorials/pbmc_qc.ipynb`](docs/tutorials/pbmc_qc.ipynb) (PBMC chr21: counts -> QC -> filter -> Scanpy clusters -> per-cluster bigWigs). Install the extra with `uv pip install -e ".[docs]"`; the chr21 slice is downloaded from 10x Genomics by `docs/tutorials/make_tutorial_data.py`.

Threads: most commands take `-p/--threads` (default 4); `scFragCoverage` is single-threaded and takes no `-p`. The tutorial and the benchmarks pass 16, the same as the sc10k (scverse) and r10k (Seurat/Signac) reference runs.

Tutorial: [`docs/tutorials/brain10k_multiome.ipynb`](docs/tutorials/brain10k_multiome.ipynb) (10x GEM-X brain 10k, whole genome, about 3.6 GB download from 10x Genomics by `docs/tutorials/make_brain10k_data.py`: RNA, ATAC and WNN multiome with `scRNA`, `scSpectral`, `scNeighbors`, `scWNN`, `scCluster`, `scEval`; reference numbers in `docs/tutorials/brain10k_reference.tsv`).

Benchmark: [`docs/benchmarks/brain10k_vs_scverse.ipynb`](docs/benchmarks/brain10k_vs_scverse.ipynb) (10x GEM-X brain 10k, whole genome, vs SnapATAC2, both at 16 threads: same FRiP/TSS values, about 10x faster (59.65 s vs 594.33 s); re-run with `docs/benchmarks/bench.py`). Peak memory is not compared: the SnapATAC2 run reports one process-wide RSS value, so the memory ratio is not valid.

Benchmark: [`docs/benchmarks/brain10k_pipeline_vs_scverse.ipynb`](docs/benchmarks/brain10k_pipeline_vs_scverse.ipynb) (RNA, ATAC and WNN vs scanpy, SnapATAC2 and muon: cells, clusters, silhouette, ARI vs Azimuth, UMAPs, wall time and memory at 16 threads; re-run with `docs/benchmarks/bench_pipeline.py`).

## Tools

| Tool | Status |
|---|---|
| `scSplit` | BAM (`CB` tag) or 10x `fragments.tsv.gz` -> one file per cluster. Output feeds `bamCoverage` / `computeMatrix` / `plotHeatmap`. |
| `scCountMatrix` | Rust. Fragments -> cells x tiles, peaks or TSS windows (AnnData Zarr). Tiles, peaks, TSS; fragments or BAM input. |
| `scGeneMatrix` | Gene activity matrix (cells x genes) from fragments + GTF; matches SnapATAC2 `make_gene_matrix` entry for entry. |
| `scQC` | Rust (`scQC-rs`). Appends `n_fragments`, fragment length stats, `nucleosome_ratio`, `FRiP`, `TSS_enrichment` to `obs` of ATAC Zarr. |
| `scMuData` | Python. Joins ATAC Zarr + RNA H5AD -> MuData H5MU (inner/outer join on barcodes). |
| `scAlignmentSieve` | Rust (`scAlignmentSieve-rs`). Barcode-aware BAM filter: MAPQ, SAM flags, fragment length, blacklist, barcode whitelist, ATAC shift (`--offset`), `--extend-reads`/`--center-reads`. With `--offset`, keeps the CB tag only: SEQ and QUAL are dropped and the CIGAR is collapsed to one `M` (deepTools PR 1510 `apply_shift`). |
| `scFragCoverage` | Rust (`scFragCoverage-rs`). Per-cluster bigWig/bedGraph from fragments. CPM/RPKM/None. |
| `scPeakCall` | Rust (`scPeakCall-rs`). Per-cluster MACS3 peak calling from fragments (Tn5 insertion sites, `--nomodel --shift -75 --extsize 150`) plus an ArchR-style fixed-width (`--width`, default 501) union peak set, `union.bed`, for `scCountMatrix --peaks`. Needs the `macs3` executable (`--macs3`). Peaks on contigs missing from `--chrom-sizes` are dropped and counted. Writes `clusters/*.narrowPeak`, `union.bed`, `summary.tsv`. |
| `scRNA` | Rust (`scRNA-rs`). 10x `.h5` -> AnnData Zarr with QC, HVG (Seurat v3), scaling, PCA. Cells failing `--min-genes` (default 200) or `--max-pct-mt` (default 20, numeric only: `pct_mt` is near zero in nuclei, so a MAD rule cuts every cell with detectable mito reads) are dropped from the store and flagged in `<output>.qc.tsv`. `--min-genes` can be `auto`: MAD lower bound (3 x 1.4826 x MAD) on log1p `n_genes`, printed to stderr; copy the printed number back as a literal to reproduce a run. `--select-pcs elbow\|jackstraw\|both` (default `none`: output unchanged) chooses how many of the `--n-pcs` PCs to use downstream; `X_pca` keeps all `--n-pcs` columns and the choice goes to `uns/pca_n_pcs_elbow` / `uns/pca_n_pcs_jackstraw` plus `<output>.pca_stats.tsv` (per-PC variance ratio, elbow flag, JackStraw p). *Elbow*: maximum distance to the chord of the singular-value curve over the fitted PCs (no thresholds; the PC where the curve turns flat is the first one dropped; it depends on the `--n-pcs` window). *JackStraw* (Seurat `JackStraw`/`ScoreJackStraw`): each of `--jackstraw-replicates` (100) replicates permutes `--jackstraw-prop` (0.01) of the HVGs across cells and refits; the permuted genes' loadings are the null per PC, giving an empirical p per gene and PC, then a one-sided KS test of each PC's gene p-values against Uniform (Seurat's proportion test at 1e-5 needs far more null draws than 100 replicates give); the leading PCs with p < `--jackstraw-alpha` (0.05) are kept. The refit goes through the gene Gram matrix (only the permuted rows/columns change), deterministic for a fixed `--seed` and `-p`. JackStraw is permissive on large datasets (all 50 PCs on brain10k); the elbow is the conservative choice. Alternatives not implemented: Horn's parallel analysis, Marchenko-Pastur edge, Gavish-Donoho threshold. HVG selection (top `--n-hvg`, default 2000) is `--hvg-method`: `loess_variance` (default: variance of loess-standardized clipped raw counts, `--hvg-span` 0.3), `binned_dispersion` (dispersion of the log-normalized data normalized within mean bins: `--hvg-n-bins` 20, `--hvg-binning width\|quantile`, `--hvg-disp-norm zscore\|mad`, `--hvg-scale log\|linear`; any of `--hvg-min-mean/--hvg-max-mean/--hvg-min-disp` switches to cutoff selection and ignores `--n-hvg`) or `pearson_residuals` (variance of analytic Pearson residuals of the raw counts, `--hvg-theta` 100). `--hvg-preset` bundles a method with the parameters of another framework (`seurat_v3` = Seurat vst / scanpy seurat_v3 / scvi-tools, `seurat` = scanpy seurat / Seurat dispersion, `cell_ranger`, `pearson_residuals`); explicit `--hvg-*` flags override the bundle, flags the method does not use are an error. Without any `--hvg-*` flag the store is identical to earlier versions; with one, `uns/hvg` records the method and parameters, and `binned_dispersion` / `pearson_residuals` add `var/dispersions`, `dispersions_norm` / `residual_variances` (`var/highly_variable` and `highly_variable_rank` always keep their meaning, `variances_norm` is written by `loess_variance` only). On brain10k the top-2000 sets of the other presets overlap the default one at Jaccard 0.25 (`seurat`), 0.35 (`cell_ranger`) and 0.31 (`pearson_residuals`). |
| `scDoublet-rna` | Rust (`scDoublet-rna-rs`). Scrublet-style doublet detection on the `scRNA` Zarr (needs `layers/counts`, `var/highly_variable`). Sums raw counts of random cell pairs (`--sim-ratio`, default 2), normalises like the store, scales with the observed cells' HVG statistics, projects into a PCA fitted on the observed cells (`--n-pcs`, default 30; also `auto-elbow` / `auto-jackstraw`, which fit `--max-pcs` (50) PCs, cut at the choice and write `<stem>.pca_stats.tsv`), and scores every cell by its fraction of simulated neighbours with Scrublet's `--expected-doublet-rate` (default 0.06) adjustment; `--n-neighbors` defaults to round(0.5 sqrt(n_cells)). `--threshold auto` (default) takes the minimum between the two modes of the simulated scores and fails, printing a score summary, if they are not clearly bimodal (continuous populations such as brain nuclei often are not: the simulated doublets then have no separate mode); pass a number, or `expected` to flag the top `--expected-doublet-rate` fraction (ties at the cut are not flagged). Cells above the threshold are removed: `<output>` holds the kept cells, `<output stem>.doublets.zarr` the removed ones (always written; zero cells if none), both with obs `doublet_score` and `predicted_doublet`. `<stem>.doublet_scores.tsv` covers all cells, `<stem>.doublet_hist.tsv` has the score histograms. `obsp` graphs of the input are not carried over (stale after dropping cells). Exact kNN, so deterministic for a fixed `--seed` and `-p`. |
| `scDoublet-atac` | Rust (`scDoublet-atac-rs`). Same Scrublet scheme on an ATAC tile/peak Zarr (raw counts in `X`, as written by `scCountMatrix`); uses only the count matrix, so it runs before QC, spectral embedding or clustering. Cells with an `X` row sum below `--min-counts` (default 1000) are not scored: they stay in `<output>` with a NaN score. Features: the `scSpectral` selection (`--n-features` 50000, `--filter-quantile` 0.005). Doublets are sums of random cell pairs, placed with the same transform as the observed cells in an LSI space fitted on them: TF-IDF (`ln(1 + tf*idf*1e4)`), L2 row norm, randomised uncentred SVD, first component dropped, `--n-pcs` (default 30) kept. kNN, Bayesian score, `--threshold auto` (fails loudly if the simulated scores are not bimodal) or `expected` (top `--expected-doublet-rate` fraction), outputs and `obsp` handling are those of `scDoublet-rna`. Exact kNN, deterministic for a fixed `--seed` and `-p`. |
| `scSpectral` | Rust (`scSpectral-rs`). Spectral embedding of a peak or tile matrix (SnapATAC2 cosine path, block subspace iteration). Cells failing `--min-fragments` (default 1000) or `--min-tsse` (default 5) stay in the store with NaN `X_spectral` rows. Either value can be `auto`: MAD lower bound (3 x 1.4826 x MAD) on log1p `n_fragments` or `TSS_enrichment`, printed to stderr. With zero MAD (more than half of the cells share one value) the bound is the median, so only cells strictly below that value are dropped. On brain10k the `auto` gates moved the kept cells away from the sc10k and r10k sets and did not clearly improve agreement with Azimuth labels, so keep the defaults unless a dataset needs `auto`. `scWNN` keeps a barcode only if it passes both the `scRNA` and the `scSpectral` gate. |
| `scNeighbors` | Rust (`scNeighbors-rs`). kNN (exact or HNSW) + UMAP connectivities on any `obsm`. `-k` counts non-self neighbours; scanpy counts the cell itself, so scanpy `n_neighbors=15` equals `-k 14` (edge Jaccard 0.991 on 9840 ATAC cells). `obsp/<key>_distances` uses scanpy's row order: self at 0 first, then neighbours ascending by distance. `--n-dims` also takes `auto-elbow` (from `uns/pca_n_pcs_elbow`, else computed on the fly from `uns/pca_variance_ratio`) or `auto-jackstraw` (needs `scRNA --select-pcs`); `X_pca` only. The same flag values work in `scEval --n-dims` and `scWNN --n-dims1/--n-dims2`. |
| `scWNN` | Rust (`scWNN-rs`). WNN for two AnnData stores -> `wnn_connectivities`. Defaults follow Seurat `FindMultiModalNeighbors`: per-cell L2 normalisation (`--no-l2-norm` off), SNN far-neighbour bandwidth, nearest-distance offset, weight ratio clipped to [0,200] (`--muon` for muon's kernels; `--muon --no-l2-norm` is muon parity). |
| `scCluster` | Rust (`scCluster-rs`). Leiden (`single-clustering`) on any `obsp` graph; `--restarts N` (default 10) keeps the highest-modularity run; `--unweighted` ignores edge weights (Seurat-like; default is weighted, scanpy-like). |
| `scEval` | Rust (`scEval-rs`). Silhouette, ARI, NMI on embeddings vs reference labels. |

## Build

```bash
# Rust binaries (release)
cargo build --release --manifest-path rust/Cargo.toml

# Python package (editable, with test deps)
uv pip install -e ".[test]"
```

The `sc*` commands are thin wrappers around the `*-rs` binaries. A wrapper looks for its binary in `$CELLTOOLS_BIN_DIR`, then on `PATH`, then in `rust/target/{release,debug}` of the source tree. A `pip install .` (non-editable) ships no binaries, so put them on `PATH` or set `CELLTOOLS_BIN_DIR`.

## Quick test

```bash
# Fast suite (CI parity, no real data needed)
uv run --extra test pytest -q --ignore=tests/test_scmudata_gate.py --ignore=tests/test_sccountmatrix_gate.py

# Gate tests (need data/ directory)
uv run --extra test pytest -q tests/test_scqc_gate.py
```

## Roadmap

- `scDoublet-rna`: Scrublet-style doublet scoring, done. Flagged cells are dropped from the main Zarr and written to a second Zarr for inspection.
- `scDoublet-atac`: Scrublet-style scoring in an LSI space, done. An AMULET-style variant (overlapping fragments, needs the fragments file) is planned as a separate algorithm.
- `scDoublet-multiome`: planned. Aggregates the RNA and ATAC score tables of the same cells (each computed independently, from raw counts only) into one call.
- `scDoublet`: planned. One command that detects the input (RNA, ATAC or multiome) and runs the matching tool(s).
- Doublet tools never use clusters, labels, DE or any other downstream result.
