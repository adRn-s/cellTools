# scdeeptools

deepTools-style utilities for single-cell data. scATAC first, multiome later.
Native format: AnnData (Zarr), MuData for multiome.

Docs: [`docs/SPEC.md`](docs/SPEC.md) (what), [`docs/PLAN.md`](docs/PLAN.md) (phases and gates), [`docs/DESIGN.md`](docs/DESIGN.md) (why), [`docs/DATA.md`](docs/DATA.md) (test data).

Tutorial: [`docs/tutorials/pbmc_qc.ipynb`](docs/tutorials/pbmc_qc.ipynb) (PBMC chr21: counts -> QC -> filter -> Scanpy clusters -> per-cluster bigWigs). Install the extra with `uv pip install -e ".[docs]"`; the chr21 slice is downloaded from 10x Genomics by `docs/tutorials/make_tutorial_data.py`.

Tutorial: [`docs/tutorials/brain10k_multiome.ipynb`](docs/tutorials/brain10k_multiome.ipynb) (10x GEM-X brain 10k, whole genome, about 3.6 GB download from 10x Genomics by `docs/tutorials/make_brain10k_data.py`: RNA, ATAC and WNN multiome with `scRNA`, `scSpectral`, `scNeighbors`, `scWNN`, `scCluster`, `scEval`; reference numbers in `docs/tutorials/brain10k_reference.tsv`).

Benchmark: [`docs/benchmarks/brain10k_vs_scverse.ipynb`](docs/benchmarks/brain10k_vs_scverse.ipynb) (10x GEM-X brain 10k, whole genome, vs SnapATAC2, both at 16 threads: same FRiP/TSS values, ~10x faster, ~2.7x less peak memory; re-run with `docs/benchmarks/bench.py`).

Benchmark: [`docs/benchmarks/brain10k_pipeline_vs_scverse.ipynb`](docs/benchmarks/brain10k_pipeline_vs_scverse.ipynb) (RNA, ATAC and WNN vs scanpy, SnapATAC2 and muon: cells, clusters, silhouette, ARI vs Azimuth, UMAPs, wall time and memory at 16 threads; re-run with `docs/benchmarks/bench_pipeline.py`).

## Tools

| Tool | Status |
|---|---|
| `scSplit` | BAM (`CB` tag) or 10x `fragments.tsv.gz` -> one file per cluster. Output feeds `bamCoverage` / `computeMatrix` / `plotHeatmap`. |
| `scCountMatrix` | Rust. Fragments -> cells x tiles, peaks or TSS windows (AnnData Zarr). Tiles, peaks, TSS; fragments or BAM input. |
| `scQC` | Rust (`scQC-rs`), one contig per thread (`-n`). Appends `n_fragments`, fragment length stats, `nucleosome_ratio`, `FRiP`, `TSS_enrichment` to `obs`. FRiP and TSS follow SnapATAC2 v2.10.0 (per-cell corr >= 0.99 on a PBMC chr21 slice); not compared with ArchR. `-t` takes a GTF (`--tss-feature transcript` default) or a BED with an optional strand column. |
| `scMuData` | ATAC (Zarr) + RNA (H5AD) -> `.h5mu`, `--join inner\|outer`, `uns["barcode_summary"]`. |
| `scRNA` | Rust. Counts H5 -> normalize, log1p, `seurat_v3` HVGs, PCA (`X_pca`). Matches scanpy on brain10k: 10,045 cells, 2000/2000 HVG overlap, PC \|corr\| >= 0.99. |
| `scSpectral` | Rust. Cosine spectral embedding of a tile matrix (`X_spectral`). Eigenvalues within ~1.7% of SnapATAC2 on brain10k (30 power iterations). |
| `scNeighbors` | Rust. Exact or HNSW kNN on an `obsm` key -> `obsp/{key}_connectivities` (UMAP fuzzy set, scanpy layout) and `_distances`. Rows with NaN embedding are skipped. |
| `scWNN` | Rust. muon WNN port for two stores: shared barcodes, per-modality weights, `wnn_connectivities`. Weights corr 0.94 and edge Jaccard 0.86 vs muon (bandwidth uses a seeded random sample; muon's NN-descent bandwidth is not reproducible). |
| `scCluster` | Rust. Leiden on any `obsp` graph (`--graph`, `--key-added`, `--resolution`, `--seed`). |
| `scEval` | Rust. Silhouette on an `obsm` embedding, ARI/NMI vs a reference `obs` column; TSV out. Matches sklearn. |

## scSplit

Why: deepTools assumes one BAM per sample. `scSplit` makes one file per cluster
(pseudobulk) so `bamCoverage`, `computeMatrix` and `plotHeatmap` work unchanged.

```
scSplit -i fragments.tsv.gz -c clusters.tsv -o out/
scSplit -i possorted.bam   -c clusters.tsv -o out/ [--tag CB]
```

Input and output:

| | BAM | Fragments |
|---|---|---|
| Input | any BAM with a barcode tag; streamed once, no index needed | bgzip + tabix (`-p bed`), barcode in column 4 |
| Output | `<cluster>.bam` + `.bai` | `<cluster>.fragments.tsv.gz` + `.tbi` |
| Order | input order kept; outputs are indexed, so input must be coordinate-sorted | input order kept |
| Content | header and reads copied unchanged | lines copied verbatim, extra columns kept |

`clusters.tsv`: `barcode<TAB>cluster`, no header; blank and `#` lines skipped.

Behaviour to know:

- Barcodes not in `clusters.tsv` are dropped. BAM reads without the tag are dropped. No warning.
- Barcodes match as exact strings. `AAAC-1` does not match `AAAC`; normalise first.
- A barcode listed twice keeps its last cluster.
- Existing output files are overwritten silently. Pass `--no-overwrite` to fail instead if any output file already exists.
- Cluster labels become file names (`[A-Za-z0-9._-]` kept, rest `_`). Labels that
  collide after this (`a/b`, `a_b`) are an error.
- All clusters are written in one pass, so one file handle per cluster stays open.
  The soft ``RLIMIT_NOFILE`` is raised to the hard limit at startup (no root needed).
  If the hard limit is still too low, the program exits before writing anything.
- Per-cluster record counts go to stderr. Exit code is non-zero only if nothing matched.
- Verified (2026-10-10, `pbmc_granulocyte_sorted_3k`): per-cluster fragment counts equal an
  independent `zcat | awk` count; 1000 clusters at soft limit 256 works via the rlimit raise;
  the 7.5 GB BAM split took 23 min 37 s (see `docs/PLAN.md`, Phase 1).

Code: `src/scdeeptools/scsplit.py`; module docstring lists the same rules.
Tests: `tests/test_scsplit.py`.

## scCountMatrix

Why: a cells x features count matrix for scverse tools (Scanpy, SnapATAC2), from fragments, without R.

```
scCountMatrix -i fragments.tsv.gz -o out.zarr --chrom-sizes GRCh38.chrom.sizes --bins 500
scCountMatrix -i fragments.tsv.gz -o out.zarr --chrom-sizes GRCh38.chrom.sizes --peaks peaks.bed
scCountMatrix -i fragments.tsv.gz -o out.zarr --chrom-sizes GRCh38.chrom.sizes --tss genes.gtf.gz --flank 2000
```

```
scCountMatrix -i possorted.bam -o out.zarr --chrom-sizes GRCh38.chrom.sizes [--bam-tag CB] [--min-mapq 30 --drop-duplicates]
```

Exactly one feature set: `--bins N` (default 500 if none is given), `--peaks`, or `--tss`. Two is an error.
Add `--barcodes whitelist.tsv` to set rows, `--binarize` for 0/1, `--standard archr` for ArchR rules (default is `snapatac2`), `-p N` for threads.

Input and output:

| | Input | Output |
|---|---|---|
| Fragments | bgzip + tabix (`.tbi`), barcode in column 4 | AnnData Zarr: `X` CSR `uint32` (cells x features), `obs` = barcodes, `var` = features |
| BAM (`-i *.bam`) | coordinate-sorted, with `.bai`; barcode from `--bam-tag` (default `CB`) | same as fragments |
| `--bins N` | tiles of N bp per contig | `var` = `chrom:start-end` |
| `--peaks` | BED3+, 0-based half-open | `var` = `chrom:start-end` as written in the BED |
| `--tss` | GTF (`.gz` ok; `--tss-feature gene` default, or `transcript`) or BED (chrom, 0-based TSS, optional strand and name), chosen by extension | `var` index = `gene_id` / `transcript_id` / BED name; `var` columns `gene_name`, `chrom`, `tss`, `strand` |

Behaviour to know:

- Counts are raw by default (ArchR stores 0/1; use `--binarize`). Fragments input is never shifted (10x files are already offset).
- `--standard` picks the counting rules. `snapatac2` is the default; `archr` reproduces ArchR 1.0.3.

| Rule | `--standard snapatac2` (default) | `--standard archr` |
|---|---|---|
| Reference | SnapATAC2 2.10.0 `add_tile_matrix`, `make_peak_matrix`, `make_fragment_file` | ArchR 1.0.3 `TileMatrix`, `addPeakMatrix`, `createArrowFiles` |
| Tile index | 0-based, `(pos - 1) / N`, `ceil(len/N)` tiles | `trunc(pos / N)` |
| Counting unit | paired-insertion: a fragment counts once per tile or feature that holds both its ends | Tn5 insertions: both ends, 2 per fragment; a fragment inside one peak adds 2 |
| Overlapping peaks | a fragment counts once in each peak that holds both ends | an insertion counts in every peak that contains it |
| Fragment size window | none (`--min-frag-size 0`, no max) | 10..2000 bp |
| `--exclude-chr` default | `chrM,chrY,M,Y` | `chrM,chrY` |
| BAM records | proper pair; both mates MAPQ >= 30 (`--min-mapq`); neither duplicate-flagged; unmapped / secondary / supplementary / QC-fail skipped | proper pair, forward-strand record only; no MAPQ or duplicate filter unless `--min-mapq` / `--drop-duplicates` |
| BAM coordinates | `start = pos0 + 4`, `end = pos0 + abs(tlen) - 5`; pairs with `end <= start` dropped | `start = pos + 4`, `end = pos + abs(tlen) - 1 - 5` (1-based `pos`); also drops width < 11 bp, as ArchR's `.bamToTmp` does |
| BAM barcode | tag (`--bam-tag`, default `CB`) | tag (`--bam-tag`, default `CB`); ArchR itself uses the read name |

- Both standards read BAM offsets from `--offset-plus` / `--offset-minus` (4 / -5). The BAM-only flags are an error with fragments input.
- Under `archr`, 10x fragments are deduplicated and MAPQ-filtered but a BAM is not: use `--drop-duplicates --min-mapq 30` to get close.
- Where `archr` deliberately differs from real ArchR: no cell filters (ArchR defaults to `minFrags` 1000, `minTSS` 4); peaks are not capped at 4 (`min(ours, 4)` equals `addPeakMatrix(ceiling = 4)`); `--tss` gives plain `[TSS - flank, TSS + flank]` windows, which ArchR does not have.
- **Verified against ArchR 1.0.3 (R 4.3.3) on the chr21 test slice (2707 cells):** with `--standard archr`, the tile matrix (500 bp, raw and `--binarize`) equals ArchR's `TileMatrix` entry for entry; peak matrix raw equals ArchR with `ceiling = Inf` (and `min(ours, 4)` equals the `ceiling = 4` default); TSS windows (raw and `--binarize`) and BAM input (raw and `--binarize`, `nChunk = 1` — ArchR counts reads crossing chunk borders twice) all match entry for entry. Gene scores are not implemented (ArchR's `GeneScoreMatrix` uses a gene-body/TSS-exon model we do not build). Tests: `tests/test_sccountmatrix_archr*.py` (need an R env; set `ARCHR_RSCRIPT`, skipped otherwise).
- **Verified against SnapATAC2 2.10.0 on the same slice (the scverse reference):** with `--standard snapatac2`, tiles (`add_tile_matrix`), `--peaks` (`make_peak_matrix`) and `--tss` windows (`make_peak_matrix` on the window strings; SnapATAC2 starts are 0-based) equal SnapATAC2 entry for entry. The `archr` peak rule equals SnapATAC2's `insertion` strategy when the size filter is off. BAM input equals fragments from `make_fragment_file` (see above). Output is AnnData/Zarr (CSR `uint32`, unique names); `tests/test_sccountmatrix_scverse.py` checks scanpy PCA, SnapATAC2 `select_features`/`spectral`, and MuData for both standards.
- **Gene activity:** `scGeneMatrix -i frags.tsv.gz -o genes.zarr --chrom-sizes sizes --genes anno.gtf` calls SnapATAC2 `make_gene_matrix` (needs `pip install 'scdeeptools[snapatac2]'`). Not reimplemented: SnapATAC2's gene region is not a plain body-plus-upstream window (e.g. BACH1: 5560 vs 6974 counts), so a native copy would not match. Output equals a direct SnapATAC2 call (`tests/test_sccountmatrix_snapatac2.py`).
- Peaks on contigs not in `--chrom-sizes` or in `--exclude-chr` (default `chrM,chrY`) are dropped; the count goes to stderr.
- Duplicate `chrom:start-end` peak names are an error.
- Genes on excluded or unknown contigs are dropped; the count goes to stderr.

Load the store with `anndata.read_zarr(...)`; SnapATAC2, Scanpy and MuData take that AnnData directly. Full-dataset timing: `docs/GATE_C.md`, `docs/PLAN.md`. Not done: Python wrapper, BAM timing on the full 7.5 GB file.

Code: `rust/src/` (`main.rs`, `count.rs`, `features.rs`). Rules: `docs/SPEC.md`, "scCountMatrix".
Tests: `tests/test_sccountmatrix_gate.py` (needs `cargo build` and the chr21 data), `tests/test_sccountmatrix_archr.py` (needs an ArchR R env).

## Docs policy

Every tool ships with: module docstring (why + behaviour + limits), function
docstrings (contract), a README section, and tests for each documented rule.
Change behaviour -> change the docs in the same commit. Design decisions go in
`docs/DESIGN.md`.

## Dev

```
uv venv && SETUPTOOLS_SCM_PRETEND_VERSION=0.0.1 uv pip install -e '.[test]'
.venv/bin/pytest
```
