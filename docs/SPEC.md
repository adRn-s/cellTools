# scdeeptools spec

Status: living document. Update in the same commit as any behaviour change.
Phase status lives in `PLAN.md`, not here.

## Goal

deepTools-style, fast, composable CLI tools for single-cell chromatin data.
scATAC first, then multiome (ATAC + RNA). Output must load in the scverse
ecosystem (Scanpy, SnapATAC2, Muon) without conversion.

## Non-goals

Clustering, UMAP, peak calling, doublet detection, RNA quantification.
SnapATAC2, ArchR, Signac and CellRanger-ARC do these. We consume their
outputs (cluster labels, peaks, shared barcodes).

## Why single cell does not fit deepTools as is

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
| Peaks / TSS / bins | BED or GTF, for `scCountMatrix` and `scQC` |

## Output format

Native: AnnData on-disk spec in a Zarr store. Export: `.h5ad`. Multiome:
MuData with `atac` and `rna` modalities. HDF5 is not the working format
(no concurrent writes). 10x mtx is lossy and not supported.

| Slot | Content |
|---|---|
| `X` | CSR, cells x bins/peaks, uint32 counts, row-chunked |
| `obs` | barcode index, n_fragments, TSS enrichment, FRiP, nucleosome signal, cluster |
| `var` | `chr:start-end` index, plus `chrom`, `start`, `end` |
| `uns` | genome, bin size, source file, tool version |

Plain scverse layout only; no custom slots in v1.
SnapATAC2 2.10.0 cannot read the Zarr store (HDF5 only); use `.h5ad` export for it (see PLAN, phase 2 gate a).
On-disk Zarr is **v3** (what `anndata-zarr` 0.2.0 writes); readers need a Zarr-v3-capable `anndata` (0.13.4 tested; 0.10.9 fails).
Compatibility is a tested requirement, not a goal (see PLAN, Phase 2 gate).

## Tools

### scSplit (phase 1, done)

Fragments or BAM + clusters -> one file per cluster. Contract: README and
`scsplit.py` docstring.

### scCountMatrix (phase 2)

```
scCountMatrix -i fragments.tsv.gz -o out.zarr --chrom-sizes sizes.tsv
              (--bins N | --peaks peaks.bed | --tss genes.gtf[.gz] [--flank N])
              [--barcodes whitelist.tsv] [--binarize]
              [--exclude-chr chrM,chrY] [--min-frag-size 10] [--max-frag-size 2000] [-p threads]
```

- Exactly one feature set: `--bins N` (default 500 when none of the three is given), `--peaks`, or `--tss`.
### scQC (phase 3, in progress)

Appends cell-level QC metrics to `adata.obs`.

| Metric | Definition |
|---|---|
| `TSS_enrichment` | Ratio of Tn5 insertions in ±2000bp TSS window vs flank |
| `FRiP` | Proportion of Tn5 insertions in peaks |
| `nucleosome_signal` | Signal in fragment distribution at ~147bp |
| `n_fragments` | Total fragments per cell |

  Two or more is a CLI error (clap `conflicts_with`). `--flank` only with `--tss`.
### scMuData (phase 4, in progress)

Consolidates ATAC (Zarr) and RNA (H5AD) into a MuData object.

| Modality | Path | Format |
|---|---|---|
| `atac` | `atac.zarr` | AnnData Zarr (scCountMatrix output) |
| `rna` | `rna.h5ad` | AnnData HDF5 (standard Scanpy input) |

Output format: `.h5mu` (MuData HDF5).

- Rows = barcodes (whitelist if given, else all barcodes seen). Columns = tiles, peaks, or TSS windows.
- Value = number of Tn5 **insertions** (both fragment ends, 2 per fragment) falling in the feature.
  Decided 2026-10-10. See "ArchR as reference" below for the full rule set.
- Parallel by contig; merge to CSR (rows sorted by column); `uint32` values.
- Input: tabix fragments, or a BAM (`-i *.bam`, needs `.bai`). BAM rule = ArchR (see "ArchR as reference"); opt-in `--min-mapq`, `--drop-duplicates`; barcode from `--bam-tag` (default `CB`), not the read name as in ArchR.
- Must pass the round-trip gate (PLAN Phase 2).

**Peaks (`--peaks peaks.bed`).**
- BED3+, 0-based half-open, tab separated. Extra columns ignored. `#`, `track`, `browser` lines and blank lines skipped.
- Columns = peaks in file order. `var` name = `chrom:start-end` using the BED coordinates as written.
- Duplicate `chrom:start-end` names are an error, naming the line.
- Insertion at 1-based position `p` is in peak `(s0, e)` iff `s0 + 1 <= p <= e`.
- Overlapping peaks are allowed. One insertion adds 1 to every peak that contains it (double assignment).
- Peaks on contigs not in `--chrom-sizes` or in `--exclude-chr` are dropped; the count goes to stderr.
- Peaks on a contig absent from the tabix index are kept as empty columns.

**TSS windows (`--tss genes.gtf[.gz] [--flank N]`, default flank 2000).**
- Reads `gene` features only. Gzip (multi-member) accepted by `.gz` suffix (flate2).
- One column per gene, in GTF order. TSS = `start` (1-based) for `+`, `end` for `-`.
- Window (1-based inclusive) = `[tss - flank, tss + flank]` clipped to `[1, chrom length]`.
- `var` index = `gene_id`. Only the index is written; `gene_name`, `chrom`, `tss`, `strand` are not
  written yet (not done: anndata 0.7 `set_var` takes a polars frame; left out to keep this change small).
- Missing `gene_id` is an error with line number. Genes on excluded or unknown contigs are dropped; the count goes to stderr.
- Windows from different genes may overlap; an insertion counts for each gene whose window contains it.

**`uns` keys written.** `feature_set` (`tiles`|`peaks`|`tss`), `tile_size` (tiles only), `flank` (tss only),
`features_file` (peaks and tss), `binarized`, `source`, `tool`, `tool_version`.

- Phase 2 gate: see docs/PLAN.md.

### scQC (phase 3)

Per-cell TSS enrichment, FRiP, fragment-size distribution, nucleosome signal,
written into `obs` of an existing store (or TSV). Definitions must be written
down with a reference before coding, so values are comparable with
SnapATAC2/ArchR.

### Multiome (phase 4)

MuData with `atac` + `rna`. Barcodes: intersection of both modalities,
recorded in `uns`. RNA counts are taken from CellRanger-ARC output, not
computed here.

### Shared core and alignment tools (phases 5-6)

See PLAN. Design constraint: reuse deepTools' Rust filtering, region/bin and
normalisation code rather than reimplement it.

## ArchR as reference

Project decision (2026-10-10): where behaviour is a judgement call, follow ArchR and say so in the docs.
Defaults below were read from the ArchR source (`R/CreateArrow.R`, `R/MatrixTiles.R`, master branch,
2026-10-10) and the reference pages for `createArrowFiles` / `addTileMatrix`. Rows marked *unverified*
were not read from source (none left in this table).

| Rule | ArchR | scdeeptools |
|---|---|---|
| Counting unit | Tn5 insertions: both fragment ends go into the tile index, `i = c(trunc(start/tileSize), trunc(end/tileSize)) + 1` | same |
| Tile size | `tileSize = 500` | `--bins` default 500 |
| Binarize | `binarize = TRUE` (stored matrix is 0/1) | **deliberate deviation**: default raw counts; `--binarize` flag turns ArchR behaviour on |
| Excluded chromosomes | `excludeChr = c("chrM", "chrY")` | same default |
| Blacklist | tiles overlapping the blacklist are zeroed | `--blacklist` option, same rule |
| Fragment size window | `minFragSize = 10`, `maxFragSize = 2000` | same defaults |
| Tn5 offsets (BAM path) | `offsetPlus = 4`, `offsetMinus = -5`: `start = pos + 4`, `end = pos + abs(isize) - 1 - 5` | same |
| Tn5 offsets (fragments path) | none: `CreateArrow.R` docs say offsets apply to BAM input only and fragment files are assumed already offset (10x standard) | same: no shift on fragments |
| Out-of-range fragments | dropped if `start < 1` or `end > chromLength` | same |
| Cell filters | `minFrags = 1000`, `maxFrags = 1e5`, `minTSS = 4` | QC filters belong to scQC (phase 3), not the count matrix |
| Peak insertion rule (`MatrixFeatures.R`, `addPeakMatrix`) | insertion = width-1 range at fragment start and end; `findOverlaps` (closed, inclusive). Peak `(s0, e)` in 0-based half-open BED is 1-based `[s0+1, e]`, so an insertion at `p` is in the peak iff `s0 + 1 <= p <= e` | same |
| Overlapping peaks | `findOverlaps` returns every pair, and each pair adds 1 to that peak's count: one insertion in two peaks counts in both (double assignment) | same: each containing peak gets +1 |
| Strand | `strand(features) <- "*"` before counting: strand ignored | peaks have no strand; TSS uses strand only to choose the TSS position, not to filter |
| Peak count cap | `addPeakMatrix(ceiling = 4)`: counts above 4 are clipped to 4 | **deviation**: no cap. Raw counts stored; `--binarize` is the only transform. Reason: the contract asks for raw insertion counts |
| TSS windows (not in ArchR) | Not checked against ArchR (unverified). The contract says `MatrixGeneScores.R` is not the model to follow | **deviation**: plain window `[TSS - flank, TSS + flank]` (default 2000), clipped to the chromosome, by contract |
| TSS enrichment | `promoterRegion = c(2000, 100)`, `nucLength = 147` | phase 3 |

**Binarize (decided 2026-10-10, user).** Default `X` = raw insertion counts (`uint32`), which differs from
ArchR's default (binarized 0/1). `--binarize` (off by default) stores 0/1 like ArchR. `uns["binarized"]`
records which was used. Reason: counts lose nothing and can be binarized later in Scanpy; the reverse is impossible.

## Quality requirements

- Every documented behaviour has a test; change behaviour -> change docs in the same commit.
- Outputs verified by loading in Scanpy (and SnapATAC2 for ATAC) in CI.
- Performance target to be set after a baseline on a real dataset (unmeasured).
