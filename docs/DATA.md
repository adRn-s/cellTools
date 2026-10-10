# Test data

Real data lives in `data/` (gitignored, not committed). Re-fetch with the URLs below.

## pbmc_granulocyte_sorted_3k (10x Multiome, ATAC + GEX)

Source: 10x Genomics, "PBMC from a healthy donor, granulocytes removed through cell sorting (3k)",
Cell Ranger ARC 2.0.0, human GRCh38. Base URL:
`https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_<suffix>`

| Suffix | Size | Used by |
|---|---|---|
| `atac_fragments.tsv.gz` (+ `.tbi`) | 467 MB (+0.7 MB) | scSplit, scCountMatrix, scQC (phases 1-3) |
| `atac_possorted_bam.bam` | 7.5 GB | BAM path of scSplit / scCountMatrix; phase 6 alignment layer. No `.bai` is shipped; create with `samtools index`. |
| `atac_peaks.bed` | 2.3 MB | scCountMatrix `--peaks`, scQC FRiP |
| `per_barcode_metrics.csv` | 78 MB | cell calls (`is_cell`), reference QC values to compare scQC against (phase 3) |
| `filtered_feature_bc_matrix.h5` | 39 MB | RNA + ATAC peak counts for called cells; RNA modality for phase 4; reference counts for the phase 2 check |
| `analysis.tar.gz` | 207 MB | 10x clustering, usable as `barcode -> cluster` input for scSplit (convert CSV to TSV) |

Sizes were read from the server headers on 2026-10-10. Checksums not verified.

### Verified facts (2026-10-10)

- All files use the `-1` barcode suffix.
- BAM: coordinate-sorted (`SO:coordinate`), `CB` tag present on 97,675 of the first 100,000 reads (reads without it are dropped by scSplit).
- **Barcode namespace:** `fragments.tsv.gz`, the BAM `CB` tag and 10x `clusters.csv` all use the `barcode` column of `per_barcode_metrics.csv` (the GEX-side barcode). The `atac_barcode` column is the physical ATAC barcode and matches *none* of them. Do not remap through it.
- `per_barcode_metrics.csv`: 662,636 barcodes, 2,711 with `is_cell=1`. The first 2M fragment lines hold 91,864 distinct barcodes, so most fragments belong to non-cell barcodes and scSplit drops them.
- Cell Ranger clusters: `analysis/analysis/clustering/gex/graphclust/clusters.csv` (2,711 cells). Converted to `clusters_graphclust.tsv` (`barcode<TAB>graphclust_<n>`, no header) for scSplit. Both files live in `data/pbmc_granulocyte_sorted_3k/`, the analysis tarball unpacked to `analysis/`.

### Derived files (all under `data/pbmc_granulocyte_sorted_3k/`, regenerate with the commands in PLAN phase 1)

`clusters_graphclust.tsv`, `split_frag/`, `split_bam/`, `bw/` (per-cluster bigWigs), `peaks_5pct.bed`
(random 5% of peaks, `awk` with `srand(1)`), `peaks.mat.gz`, `peaks_heatmap.png`.

## Running deepTools from this repo

The deepTools repo builds with maturin (Rust, `rust-htslib` -> `hts-sys` -> bindgen). This needs `libclang` and
the clang headers (EL9: `dnf install clang-devel clang-libs`, installed by root on this host 2026-10-10).
Before that install, the build failed here with bindgen errors and needed a pip-`libclang` workaround.
Verified 2026-10-10 after the install, with no workaround: `CARGO_TARGET_DIR=/tmp/fresh-target uv pip install --no-cache
--python <venv>/bin/python ../deepTools` (with `SETUPTOOLS_SCM_PRETEND_VERSION=0.0.1`) builds and installs `bamCoverage`.
The `.venv-dt/` in this repo predates the install and was built with the workaround; it still works.

## Reference annotation (GENCODE v32, stand-in for the 10x reference)

Wanted: the GTF inside `refdata-cellranger-arc-GRCh38-2020-A-2.0.0`. Not obtainable here: both the tarball
and `genes/genes.gtf.gz` on `cf.10xgenomics.com` return HTTP 403 (checked 2026-10-10, with and without a
browser User-Agent), and the Broad mirror is unreachable from this host. The 10x datasets above downloaded
from the same CDN, so the block is specific to the `supp/` reference path.

Used instead: `data/reference/gencode.v32.annotation.gtf.gz` (43 MB), from
`https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.annotation.gtf.gz`.
Reasoning: the 2020-A reference is built on GENCODE v32 (I recall; not verified from a 10x source).
Evidence it is close: 36,572 of the 36,601 gene IDs in the multiome `filtered_feature_bc_matrix.h5` are
found in v32 after stripping the `.N` version suffix. With versions kept, 0 match (the h5 has unversioned IDs).

Differences to know:
- It is **not** the 10x GTF. v32 has 60,609 `gene` records (all biotypes, `chr`-prefixed names like the
  fragments file); 10x filtered its GTF to 36,601 genes. Use the h5 gene list to restrict if exact parity matters.
- Not checked: that the 29 unmatched IDs are only 10x additions/renames.
- No `chrNameLength.txt`: take chromosome sizes from the BAM header (`pysam`), or the fragments `.tbi` contig list for names only.

## Test slice

`data/pbmc_granulocyte_sorted_3k/chr21_cells.fragments.tsv.gz` (+ `.tbi`, 4.7 MB): fragments of `chr21`
restricted to the 2,711 `is_cell=1` barcodes; 446,645 lines (made 2026-10-10 with pysam; the full file has 39 contigs
named `chr1`..`chrM` plus `KI*`/`GL*` scaffolds). Used for the phase 2 reference-count gate. Regenerate:
`pysam.TabixFile(...).fetch("chr21")` filtered on `is_cell` barcodes, then `pysam.tabix_index(preset="bed")`.
