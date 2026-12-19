# Seed derivation (cellCluster restarts)

From this release, cellCluster derives its restart and sub-seeds with SplitMix64 (`mix(seed, i)`, `rust/src/seed.rs`) instead of `seed + i`. Also changed: `cellRNA` jackstraw replicates and the `markers` downsampling per contrast.

- With `--restarts` > 1 (default 10), default outputs change versus earlier releases: labels may differ for a fixed `--seed`.
- Before, `--seed s` and `--seed s+1` shared 9 of 10 restarts, so seed-to-seed ARI for default restarts was optimistic.
- `seed_floor.py` was re-run after the change (`seed_floor_cellTools.tsv`). The other results below were produced before this change and were NOT re-run.

Scripts that run cellCluster with default restarts (or with restarts > 1) and compare seeds:

- `bench_pipeline.py`
- `cluster_resolution_auto.py`
- `like_for_like.py` ("def" setting)
- `seed_floor.py` ("default" setting)
- `spectral_drop_comp1.py`
- `vi10k_compare.py` ("def" setting)

Not affected (`--restarts 1`): `atac_embedding_diag.py`, `bench_neighbors_k.py`, `spectral_seed_skin.py`.
