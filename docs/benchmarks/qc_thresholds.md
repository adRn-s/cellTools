# QC thresholds from histograms, and droplet vs cell

How `cellQC-rna` and `cellQC-atac` choose the cell gates, what other tools do, and what we validated.
Closes the open parts of card #45 (follow-up of #16).

## What the tools print and plot

| Tool | Prints | Plots |
|---|---|---|
| `cellQC-rna` | each resolved gate (`auto`, `droplet`), failures per gate in `decisions.json` | nothing; cellStudio draws histograms of UMIs, genes, % mito, complexity with MAD suggestions |
| `cellQC-atac` | each resolved gate, cells passing | nothing in the binary; the wrapper writes a diagnostic PNG with `--plot` |

`cellQC-atac --plot FILE.png` (needs `pip install 'cellTools[plot]'`) draws, coloured by `pass_qc`:
the barcode-rank curve, the log10 `n_fragments` histogram and, with `--tss`, TSS enrichment against
fragments. Read the histogram before trusting any automatic cutoff.

## What other tools do (docs read 2026-12-17)

| Tool | Cell vs empty droplet | Quality gates |
|---|---|---|
| scverse best practices | not addressed (a barcode is not always a cell) | MAD outliers, 5 MADs for log counts, log genes, top-20 %; mito 3 MADs and above 8 % |
| Seurat (NBIS workshop) | no cell calling | violin and scatter plots, thresholds picked by eye |
| Signac | `CountFragments` cutoff 1000 | `DensityScatter` of fragments against TSS enrichment to find cutoffs, then fixed values (9000-100000 fragments, TSS > 4, nucleosome signal < 4, FRiP > 40, blacklist < 0.01) |
| DropletUtils | `barcodeRanks` (knee, inflection) and `emptyDrops` (FDR 0.01 against the ambient profile) | not covered |
| SnapATAC2 | `pp.call_cells`, the Cell Ranger OrdMag rule | `pp.filter_cells(min_counts=1000, min_tsse=5)`, `pl.tsse` |
| epiScanpy | no cell calling | coverage histogram, `filter_cells` with manual limits |

Nobody ships a data-driven rule inside the QC step except the MAD outlier rule; cutoffs come from plots.

## What we do

- Filtered input (cells already called): `auto` = MAD lower or upper bound on log1p of the metric, k = 3. Default stays a fixed number.
- Raw input with empty droplets: `--min-counts droplet` (`cellQC-rna`) and `--min-fragments droplet` (`cellQC-atac`).
  `droplet` is the count at the start of the steepest drop of the log-log barcode-rank curve (window of 0.05 decade
  in rank, scanned from rank min(100, barcodes / 10)). It needs the empty droplets in the input: on a filtered
  matrix it finds a drop in the tail and removes real small cells. `cellQC-atac-rs` sees them only when run
  without `--barcodes`; the wrapper always passes the store's cells.
- cellStudio does not take `droplet`: its schema accepts numbers and `auto`.

## Validation (brain10k multiome, 10x filtered set = 10261 barcodes)

| Input | Cutoff | Barcodes kept | In 10x set | Recall | Precision |
|---|---|---|---|---|---|
| raw GEX matrix, 721780 barcodes, `--min-counts droplet` (min_genes 200 on) | 2953 UMIs | 9550 | 9535 | 0.93 | 0.998 |
| ATAC fragments, 644847 barcodes, `--min-fragments droplet` | 6195 fragments | 9333 | 9304 | 0.91 | 0.997 |

The knee is conservative: the ATAC histogram has its trough near 1000-1300 fragments (Signac's default 1000),
and the knee sits on the rising shoulder of the main mode. Precision is high, small real cells are lost.
Pick the cutoff by hand from the `--plot` histogram when small cells matter.

Rejected: Cell Ranger's OrdMag rule (99th percentile of the top N barcodes divided by 10, what SnapATAC2
`call_cells` uses). On the same raw matrix it converged to 9981 UMIs for any start N and kept 2982 cells (recall 0.29).
Cell Ranger itself rescues the rest with an EmptyDrops step; we do not implement it.
