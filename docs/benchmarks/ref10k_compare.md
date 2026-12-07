# cellTools brain10k against the three sibling analyses

cellTools (`bench_pipeline.py`, 16 threads, peaks, k=15, Leiden resolution 1, seed 0) against `../sc10k` (Scanpy + muon, pipeline A),
`../r10k` (Seurat + Signac) and `../vi10k` (Scanpy + muon + scVI, new on 2026-11-27) on the 10x GEM-X Multiome human brain 10k.
Script: `ref10k_compare.py`; table: `ref10k_compare.tsv`. References are the `*_leiden_r1_k15` labels of each analysis (`vi10k`: `rna_clusters.tsv`,
`atac_clusters.tsv`, `wnn_clusters.tsv`).

## Cluster agreement (ARI on shared cells)

| modality | cells | cellTools vs sc10k | vs r10k | vs vi10k | sc10k vs r10k | sc10k vs vi10k | r10k vs vi10k |
|---|---|---|---|---|---|---|---|
| RNA | 10043 | 0.637 | 0.732 | 0.571 | 0.568 | 0.724 | 0.563 |
| ATAC | 9840 | 0.436 | 0.481 | 0.441 | 0.585 | 0.662 | 0.655 |
| WNN | 9506 (references: 9630) | 0.317 | 0.373 | 0.344 | 0.499 | 0.598 | 0.588 |

- RNA: cellTools agrees with each reference about as well as the references agree with each other (0.56 to 0.72).
- ATAC and WNN: cellTools is further from every reference (0.32 to 0.48) than the references are from each other (0.50 to 0.66). The ATAC embedding is the
  difference: cellTools uses a cosine spectral embedding, all three references use TF-IDF + LSI (components 2 to 30). `vi10k` and `r10k` share the
  Signac LSI and sit close together (0.65 to 0.66).
- A single seed on both sides; Leiden's own seed noise moves ARI by several hundredths (`seed_floor.py`), so read differences below about 0.05 as noise.

## What was re-run for this note

- `bench_pipeline.py --threads 16 --repeats 2` on the `cell*` binaries: cells and clusters as in the tutorial (RNA 10045 / 30, ATAC 9716 / 22, WNN 9509 / 28). Matched-step
  totals: 7.1x faster than Seurat/Signac, 11.0x faster than scverse (`brain10k_vs_seurat.ipynb`, `brain10k_pipeline_vs_scverse.ipynb`, both re-executed).
  Per step: RNA load + preprocess is now `cellQC-rna` + `cellRNA` (17.8 s, scverse 15.2 s).
- `like_for_like.py` (`like_for_like_cellTools.tsv`) and `stage_parity.py --scverse ../sc10k/results`: RNA gates pass; the three WNN gates that
  depend on the ATAC embedding fail with the known reason (spectral vs LSI).
- Not re-run: `brain10k_vs_scverse.ipynb` (SnapATAC2 timing, saved CSV inputs) and the `vi10k` scVI/MultiVI comparison (`vi10k/results/compare_scvi.tsv`).
