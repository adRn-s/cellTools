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

Times and memory from `/usr/bin/time -v`.

## Agreement with scanpy

- `--tie-correct false` (scanpy formula) against `scanpy.tl.rank_genes_groups(method="wilcoxon", tie_correct=False)` on the same store, 15 clusters vs rest: top-50 overlap 50 in every cluster. Max |z - scanpy z| 1.9e-6.
- Default run, cluster 0 vs rest, top genes: Dpt (z 59.85), Cxcl12 (54.63), Myoc (52.55), Pde11a (52.29), Gfpt2 (52.14), Ebf1 (50.09), Ly6c1 (50.04), Ifi205 (49.19).

## Deviation: store metadata rewrite

`AnnData::open` in anndata 0.7.0 (`src/anndata.rs:183`, `file.open_group("layers").or(new_mapping(&file, "layers"))`) creates `layers/zarr.json` on every open, because `or` is eager. The file's bytes stay the same; its mtime changes. The tool writes no data and no other file. The test compares file bytes. Removing the write needs a read path that skips `AnnData::open`, or an upstream fix.

## Tests

`CELLTOOLS_BIN_DIR=<release dir> uv run --offline --extra test --extra ui --extra umap --extra mcp pytest -q tests/test_cellmarkers_cli.py`: 23 passed in about 17 s, including the martzloff chain.
