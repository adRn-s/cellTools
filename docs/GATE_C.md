# Gate C: release-build timing on the full fragments file

Date: 2026-10-10
Host: `nproc` = 128 (run with `-p 128`)
Source: snapshot of `rust/` copied to `/tmp/gate-c-src`, built with `CARGO_TARGET_DIR=/tmp/gate-c-target`.
Input: `data/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_atac_fragments.tsv.gz` (467 MB, full file).

## Build

`cargo build --release` from the snapshot: **2m 02s** (cargo "Finished in"; 123 s wall including cargo startup). Build succeeded, no fixes needed.

## Results

| Run | Mode | Cells | Features | Non-zero | Wall | Peak RSS | Store size | Python read |
|---|---|---|---|---|---|---|---|---|
| a_tiles | 500 bp tiles, no whitelist | 462,221 | 6,085,107 | 51,410,579 | 0:15.33 | 3.42 GiB (3,588,412 KB) | 190.4 MiB (199,676,981 B) | OK, `(462221, 6085107) uint32` |
| b_peaks | `--peaks` (BED), `--barcodes` cell whitelist | 2,711 | 98,315 | 19,287,967 | 0:03.58 | 1.01 GiB (1,063,560 KB) | 55.7 MiB (58,442,781 B) | OK, `(2711, 98315) uint32` |
| c_tss | `--tss` GENCODE v32, `--flank 2000`, `--barcodes` cell whitelist | 2,711 | 60,005 | 17,649,607 | 0:05.49 | 0.90 GiB (941,024 KB) | 44.7 MiB (46,832,486 B) | OK, `(2711, 60005) uint32` |

All three exited 0.

Stderr notes (identical across runs, from the binary):
- `154 contigs from --chrom-sizes not in the tabix index (counted as empty)`
- b_peaks: `4 peaks dropped (contig not in --chrom-sizes or excluded)`; 98,319 BED peaks in, 98,315 columns out.
- c_tss: `604 genes dropped (contig not in --chrom-sizes or excluded)`; 60,609 GTF genes in, 60,005 columns out.

## Commands

Whitelist (CSV is comma-separated, not tab):

```
awk -F',' '$4=="1"{print $1}' data/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_per_barcode_metrics.csv > /tmp/gate-c/cells.txt   # 2,711 lines
```

Runs (`/usr/bin/time -v`, `-p 128`, stores in `/tmp/gate-c/`):

```
B=/tmp/gate-c-target/release/scCountMatrix
F=data/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_atac_fragments.tsv.gz
C=data/reference/GRCh38.chrom.sizes

/usr/bin/time -v $B -p 128 -i $F --chrom-sizes $C -o /tmp/gate-c/a_tiles.zarr
/usr/bin/time -v $B -p 128 -i $F --chrom-sizes $C -o /tmp/gate-c/b_peaks.zarr --peaks data/pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_atac_peaks.bed --barcodes /tmp/gate-c/cells.txt
/usr/bin/time -v $B -p 128 -i $F --chrom-sizes $C -o /tmp/gate-c/c_tss.zarr --tss data/reference/gencode.v32.annotation.gtf.gz --flank 2000 --barcodes /tmp/gate-c/cells.txt
```

Store reads:

```
.venv/bin/python -c "import anndata as ad; a=ad.read_zarr('/tmp/gate-c/X.zarr'); print(a.shape, a.X.dtype)"
```

## Notes

- First release-build numbers on the full 467 MB file. Parent to fold into PLAN.md.
- a_tiles has no whitelist, so it counts all 462,221 barcodes seen in the fragments file, not only the 2,711 cells.
- Peak and gene counts in the stores are below the input counts (4 peaks, 604 genes dropped); the binary's stderr attributes this to contigs missing from `--chrom-sizes` or excluded.
- No OOM, no slow-write anomaly, no errors. Only the contig notes above.
- Stores were deleted from `/tmp/gate-c/` after sizing. `/tmp/gate-c-src` and `/tmp/gate-c-target` kept (binary at `/tmp/gate-c-target/release/scCountMatrix`).
