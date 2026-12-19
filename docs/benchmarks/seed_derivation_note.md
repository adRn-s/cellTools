# Seed derivation (cellCluster restarts)

From this release, cellCluster derives its restart and sub-seeds with SplitMix64 (`mix(seed, i)`, `rust/src/seed.rs`) instead of `seed + i`. Also changed: `cellRNA` jackstraw replicates and the `markers` downsampling per contrast.

- Labels differ for a fixed `--seed`, also with `--restarts 1` (restart 0 is now `mix(seed, 0)`, not `seed`). Older results of every script that runs cellCluster are not reproducible bit for bit.
- Before, `--seed s` and `--seed s+1` shared 9 of 10 restarts with the default `--restarts 10`, so seed-to-seed ARI for default restarts was optimistic.
- Re-run on 2026-12-19 with master release binaries: see `seed_rerun_summary.md` for old vs new numbers and what changed.

Not re-run, or only partly:

- `cluster_resolution_auto.py`: SHARE-seq brain and skin graphs cannot be rebuilt (stores gone, original scSpectral settings not recorded); BMMC ATAC ran on 33,102 of 69,249 cells. The committed `.md`/`.tsv` are unchanged.
- The notebooks `brain10k_pipeline_vs_scverse`, `brain10k_vs_seurat`, `brain10k_vs_vi10k` (old numbers) were removed; their results live in `pipeline_*.tsv` and `vi10k_compare.tsv`.
- `ref10k_compare.md` prose (gates from `stage_parity.py`, not run).
- `atac_embedding_diag.py`, `bench_neighbors_k.py`, `spectral_seed_skin.py` use `--restarts 1`: they changed too (see above) and were not re-run.
