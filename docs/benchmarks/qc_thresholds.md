# QC thresholds: `auto` and `droplet` gates

This note covers the cell gates of `cellQC-rna` and `cellQC-atac`. Both tools mark cells with
`obs/pass_qc`; they remove nothing.

## Defaults

| Tool | Gate | Default |
|---|---|---|
| `cellQC-rna` | `--min-genes` | 200 |
| `cellQC-rna` | `--max-pct-mt` | 20 (numbers only) |
| `cellQC-rna` | `--max-genes`, `--min-counts`, `--max-counts`, `--min-complexity`, `--min-pct-mt` | off |
| `cellQC-atac` | `--min-fragments` | 1000 |
| `cellQC-atac` | `--min-tsse` | 5 (needs `--tss`) |

## The `auto` rule

`auto` sets the gate at a MAD bound on log1p of the metric: 3 x 1.4826 x MAD below the median for a
`--min-*` gate, above it for a `--max-*` gate. The tool prints the number. Copy it back as a literal to
reproduce a run. `auto` works on `--min-genes`, `--max-genes`, `--min-counts` and `--max-counts`
(`cellQC-rna`) and on `--min-fragments` and `--min-tsse` (`cellQC-atac`).

Use `auto` on a matrix where the cells are already called (a filtered matrix). The defaults stay fixed
numbers. On the 10x PBMC 10k v3 sample (11,769 cells) `auto` picks min_genes 633.5, max_genes 5730.8,
min_counts 1522.2 and max_counts 27924.1. On brain10k the ATAC `auto` gates did not clearly improve
agreement with Azimuth labels, so keep the defaults unless a dataset needs `auto`.

`--max-pct-mt` has no `auto`: in nuclei the mito fraction is near zero, so a MAD rule removes every cell
with any mito reads.

## The `droplet` rule

`--min-counts droplet` (`cellQC-rna`) and `--min-fragments droplet` (`cellQC-atac`) put the gate at the
barcode-rank knee: the start of the steepest drop of the log-log barcode-rank curve. Use it only on raw
input that still has the empty droplets. On a filtered matrix it finds a drop in the tail and removes
real small cells. `droplet` is a command-line option only; cellStudio accepts numbers and `auto`.

Check on brain10k multiome (10x filtered set: 10261 barcodes):

| Input | Cutoff | Kept | In 10x set | Recall | Precision |
|---|---|---|---|---|---|
| raw RNA matrix, 721780 barcodes | 2953 UMIs | 9550 | 9535 | 0.93 | 0.998 |
| ATAC fragments, 644847 barcodes | 6195 fragments | 9333 | 9304 | 0.91 | 0.997 |

The knee is conservative. Precision is high, but small real cells are lost: the ATAC histogram has its
trough near 1000-1300 fragments, well below the knee. When small cells matter, pick the cutoff by hand
from the histogram (`cellQC-atac --plot FILE.png`, or the QC histograms in cellStudio).

## When to change a gate

- Filtered input with an unusual depth: try `auto` and compare the printed value with the histogram.
- Raw input with empty droplets: use `droplet`, or a number read from the barcode-rank plot.
- Nuclei: lower `--max-pct-mt`; never rely on a MAD rule for it.
