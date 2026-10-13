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
| Peaks / TSS / bins | Peaks: BED. TSS: GTF or BED (by extension), for both `scCountMatrix` and `scQC`. Bins: `--bins N`. |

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
              (--bins N | --peaks peaks.bed | --tss genes.gtf[.gz]|tss.bed [--tss-feature gene|transcript] [--flank N])
              [--barcodes whitelist.tsv] [--binarize]
              [--standard archr|snapatac2] [--exclude-chr chrM,chrY] [--contigs chr1,chr2,...] [--min-frag-size 10] [--max-frag-size 2000] [-p threads]
```

- Exactly one feature set: `--bins N` (default 500 when none of the three is given), `--peaks`, or `--tss`.
- `--contigs a,b,...` keeps only those contigs of `--chrom-sizes` (applied after `--exclude-chr`); tiles, peaks and TSS windows on other contigs are dropped. Matching none is an error.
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

**`--standard archr|snapatac2` (tiles on a fragments file only; default `archr`).** `snapatac2` reproduces `snap.pp.add_tile_matrix(counting_strategy="paired-insertion")`:
- tile of a 1-based base `p` is `(p-1) // bin`; a fragment adds 1 to each distinct tile its two ends fall in (same tile = 1, not 2); `ceil(len/bin)` tiles per contig.
- defaults change to no fragment-size filter and `--exclude-chr chrM,chrY,M,Y`. Explicit `--min-frag-size`, `--max-frag-size`, `--exclude-chr` still win.
- `--peaks`, `--tss` or BAM input with `snapatac2` is an error (no SnapATAC2 rule was compared for them).
- Gate: `test_snapatac2_tiles_match`, entry-for-entry equal to SnapATAC2 v2.10.0 on the chr21 slice (2707 cells, 93,420 tiles). `archr` stays default because the Phase 2 gate depends on it.

- Phase 2 gate: see docs/PLAN.md.

### scQC (phase 3)

```
scQC -i atac.zarr -f fragments.tsv.gz [-p peaks.bed] [-t tss.bed]
```

Writes into `obs` of the Zarr store in place. Fragments: bgzip + tabix, 10x layout
(chrom, start, end, barcode, count). Barcodes absent from the fragments get 0. Formulas as implemented
in `src/scdeeptools/qc_logic.py`:

| `obs` column | Definition |
|---|---|
| `n_fragments` | Fragment rows per barcode (the `count` column is not expanded). |
| `mean_fragment_length`, `median_fragment_length` | Over `end - start` of those rows. |
| `nucleosome_ratio` | rows with length in [127, 167] / rows with length < 127; 0 if no short rows. |
| `FRiP` | Tn5 insertions (0-based `start` and `end - 1`, 2 per fragment; `count` ignored) in merged peaks / total insertions. 0.0 without `-p`. Matches `snap.metrics.frip(count_as_insertion=True)`. |
| `TSS_enrichment` | SnapATAC2 `tsse`. Per-base profile over `[tss-2000, tss+2000]` summed across all TSS (strand-mirrored for `-`; `count` ignored); value = mean of the 11 bases around the TSS / (mean of the outer 100 bases on each side + 0.1). `-t` takes a GTF (`.gtf`/`.gff`, `.gz` ok; `--tss-feature transcript` default, or `gene`; TSS = `start-1` for `+`, `end-1` for `-`) or a BED (chrom, 0-based TSS, optional strand `+`/`-`, default `+`); format chosen by extension. Identical (chrom, TSS, strand) entries collapse to one. 0 without `-t`. |

Validation (gate tests, chr21 slice of PBMC 3k, SnapATAC2 v2.10.0): `FRiP` vs `snap.metrics.frip` and `TSS_enrichment` vs `snap.metrics.tsse` (TSS from GENCODE v32 `transcript` records, 0-based `start-1` for `+`, `end-1` for `-`) hold per-cell correlation >= 0.99 and median ratio within [0.98, 1.02]. A brute-force reference test checks both on synthetic data (overlapping peaks and TSS, both strands, duplicate TSS, `count` > 1).

Known deviations:
- `n_fragments` counts rows, not expanded by `count`. This matches SnapATAC2.
- `count` is ignored in FRiP and TSS_enrichment (SnapATAC2 rule). An earlier version weighted by `count`; on the PBMC slice 38% of rows have `count` > 1 and that gave FRiP correlation 0.955.
- Not ArchR: ArchR's TSS enrichment uses its own window and flank settings (its docs disagree on 50 vs 101 bp smoothing) and was not run. No ArchR comparison exists [UNVERIFIED].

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
