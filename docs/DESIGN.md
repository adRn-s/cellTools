# Design decisions

## Scope

scATAC first, multiome later. Input: 10x `fragments.tsv.gz` and BAM with a
barcode tag (`CB`). Clustering, UMAP and peak calling are out of scope
(SnapATAC2, ArchR, Signac do them).

## Why a separate repo, not a deepTools fork

deepTools assumes one BAM = one sample. Single cell is one file with many
cells, and the central object is a sparse cells x bins matrix, not
bins x samples. `computeMatrix`, `plotHeatmap`, `plotProfile`, `bamCoverage`
and `bigwigCompare` work on pseudobulk bigWigs and need no change; `scSplit`
produces the per-cluster input for them.

## File format

Native: AnnData on-disk spec in a Zarr store; `.h5ad` as export. Multiome:
MuData with `atac` and `rna` modalities. HDF5 is not used as working format
because it has no concurrent writes. 10x mtx is lossy and not supported.

| Slot | Content |
|---|---|
| `X` | CSR, cells x bins/peaks, uint32 counts, row-chunked |
| `obs` | barcode index, n_fragments, TSS enrichment, FRiP, nucleosome signal, cluster |
| `var` | `chr:start-end` index, plus chrom/start/end |
| `uns` | genome, bin size, source file, tool version |

Plain scverse layout only; no custom slots in v1.

Planned tools and phases: see `PLAN.md`; behaviour contracts: `SPEC.md`.
