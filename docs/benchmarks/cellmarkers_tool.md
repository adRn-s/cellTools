# cellMarkers: run notes

Tool: `cellMarkers-rs` (Rust, `rust/src/markers_main.rs`). Wrapper: `cellMarkers` (`src/cellTools/cellmarkers.py`).
Contract: `docs/cellstudio/markers_contract.md`.

## Data and chain

martzloff `SCF-GFP_mouse_digest_cells` (7022 barcodes). `cellQC-rna --mt-prefix mt-` -> `cellRNA` -> `cellNeighbors -k 14` -> `cellCluster --resolution 0.4`.
Result: 6980 cells, 15 Leiden clusters. The spike reported 13 at the same resolution; this chain gives 15.

## Timings

Host deep19. Load average before the runs: 22.5 / 19.2 / 15.4 (1, 5, 15 min). Shared host, 128 cores. 4 threads (`-p 4`).

| run | wall | user | sys | max RSS | output lines |
|---|---|---|---|---|---|
| default (15 groups vs rest, BH, tie-corrected) | 2.13 s | 6.55 s | 0.59 s | 395 MB | 17209 |
| `--write-all` | 2.95 s | n/a | n/a | 393 MB | 304501 |
| default, no `--metadata` (5 runs) | 2.16 to 2.56 s (median 2.19 s) | n/a | n/a | n/a | 17209 (incl. header) |
| `--metadata` (synthetic `sample`, 3 values), `--groupby leiden` (5 runs) | 2.15 to 2.58 s (median 2.54 s) | n/a | n/a | n/a | 17209 (incl. header) |
| `--metadata` (synthetic `sample`, 3 values), `--groupby sample` (5 runs) | 1.09 to 1.46 s (median 1.43 s) | n/a | n/a | n/a | 1 (header only): 0 genes pass default filters, not comparable |

Stage 4 timings: wall clock per run in ms, host 1-min load 10.2 before and 9.0 after (5-min 14.0 / 13.4). Load was noisy; the default run's minimum (2.16 s) is 1.4 percent above the 2.13 s stage 3 figure and its median 2.9 percent above, inside the 10 percent limit. The metadata run's spread overlaps the default's, so its cost is not resolved above the noise.

Stage 3 row from `/usr/bin/time -v`; stage 4 rows are wall clock from `date`.

## Agreement with scanpy

- `--tie-correct false` (scanpy formula) against `scanpy.tl.rank_genes_groups(method="wilcoxon", tie_correct=False)` on the same store, 15 clusters vs rest: top-50 overlap 50 in every cluster. Max |z - scanpy z| 1.9e-6.
- Default run, cluster 0 vs rest, top genes: Dpt (z 59.85), Cxcl12 (54.63), Myoc (52.55), Pde11a (52.29), Gfpt2 (52.14), Ebf1 (50.09), Ly6c1 (50.04), Ifi205 (49.19).

## Deviation: store metadata rewrite

`AnnData::open` in anndata 0.7.0 (`src/anndata.rs:183`, `file.open_group("layers").or(new_mapping(&file, "layers"))`) creates `layers/zarr.json` on every open, because `or` is eager. The file's bytes stay the same; its mtime changes. The tool writes no data and no other file. The test compares file bytes. Removing the write needs a read path that skips `AnnData::open`, or an upstream fix.

## Tests

`CELLTOOLS_BIN_DIR=<release dir> uv run --offline --extra test --extra ui --extra umap --extra mcp pytest -q tests/test_cellmarkers_cli.py`: 33 passed (23 stage 1 to 3, 10 stage 4), including the martzloff chain.
