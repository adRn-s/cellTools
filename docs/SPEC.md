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
On-disk Zarr is **v3** (what `anndata-zarr` 0.2.0 writes); readers need a Zarr-v3-capable `anndata` (0.13.4 tested; 0.10.9 fails).
Compatibility is a tested requirement, not a goal (see PLAN, Phase 2 gate).

## Tools

### scSplit (phase 1, done)

Fragments or BAM + clusters -> one file per cluster. Contract: README and
`scsplit.py` docstring.

### scCountMatrix (phase 2)

```
scCountMatrix -i fragments.tsv.gz|bam -o out.zarr
              (--bins N | --peaks peaks.bed | --tss genes.gtf [--flank N])
              [--barcodes whitelist.tsv] [--binarize] [--genome-sizes ...] [-p threads]
```

- Rows = barcodes (whitelist if given, else all barcodes seen), columns = bins/peaks/TSS windows.
- Value = number of Tn5 **insertions** (both fragment ends, 2 per fragment) falling in the feature.
  Decided 2026-10-10. See "ArchR as reference" below for the full rule set.
- Parallel by contig; merge to CSR; zstd Zarr chunks, row-blocked.
- Must pass the round-trip gate (PLAN Phase 2).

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
| TSS enrichment | `promoterRegion = c(2000, 100)`, `nucLength = 147` | phase 3 |

**Binarize (decided 2026-10-10, user).** Default `X` = raw insertion counts (`uint32`), which differs from
ArchR's default (binarized 0/1). `--binarize` (off by default) stores 0/1 like ArchR. `uns["binarized"]`
records which was used. Reason: counts lose nothing and can be binarized later in Scanpy; the reverse is impossible.

## Quality requirements

- Every documented behaviour has a test; change behaviour -> change docs in the same commit.
- Outputs verified by loading in Scanpy (and SnapATAC2 for ATAC) in CI.
- Performance target to be set after a baseline on a real dataset (unmeasured).
