# cellTools brain10k against the three sibling analyses

cellTools (`bench_pipeline.py`, 16 threads, peaks, k=15, Leiden resolution 1, seed 0) against `../sc10k` (Scanpy + muon, pipeline A),
`../r10k` (Seurat + Signac) and `../vi10k` (Scanpy + muon + scVI, new on 2026-11-27) on the 10x GEM-X Multiome human brain 10k.
Script: `ref10k_compare.py`; table: `ref10k_compare.tsv`. References are the `*_leiden_r1_k15` labels of each analysis (`vi10k`: `rna_clusters.tsv`,
`atac_clusters.tsv`, `wnn_clusters.tsv`).

## Cluster agreement (ARI on shared cells)

| modality | cells | cellTools vs sc10k | vs r10k | vs vi10k | sc10k vs r10k | sc10k vs vi10k | r10k vs vi10k |
|---|---|---|---|---|---|---|---|
| RNA | 10043 | 0.637 | 0.732 | 0.571 | 0.568 | 0.724 | 0.563 |
| ATAC | 9840 | 0.436 | 0.478 | 0.441 | 0.585 | 0.662 | 0.655 |
| WNN | 9506 (references: 9630) | 0.325 | 0.332 | 0.325 | 0.499 | 0.598 | 0.588 |

cellTools numbers are from the build with `cellSpectral-atac --iters 100` (the default since 56add81); with the earlier fixed 30 iterations the ATAC column was
0.436 / 0.481 / 0.441 and the WNN column 0.317 / 0.373 / 0.344.

- RNA: cellTools agrees with each reference about as well as the references agree with each other (0.56 to 0.72).
- ATAC and WNN: cellTools is further from every reference (0.33 to 0.48) than the references are from each other (0.50 to 0.66). The ATAC embedding is the
  difference: cellTools uses a cosine spectral embedding, all three references use TF-IDF + LSI (components 2 to 30). `vi10k` and `r10k` share the
  Signac LSI and sit close together (0.65 to 0.66).
- A single seed on both sides. The seed standard deviation of Leiden ARI against labels was 0.003 to 0.02 in `atac_embedding_diag.md` (5 seeds, embedding and Leiden
  seed together); ARI between two clusterings moves by about as much, so read differences below about 0.03 as noise. The ATAC and WNN gaps to the references are larger than that.

## What was re-run for this note

- `bench_pipeline.py --threads 16 --repeats 2` on the `cell*` binaries with `cellSpectral-atac --iters 100` (default): cells and clusters RNA 10045 / 31, ATAC 9716 / 22,
  WNN 9509 / 29. Matched-step totals: 5.4x faster than Seurat/Signac, 6.4x faster than scverse (`brain10k_vs_seurat.ipynb`, `brain10k_pipeline_vs_scverse.ipynb`, both
  re-executed). The speedups were 7.1x and 11.0x with the fixed 30 iterations: `cellSpectral-atac` now takes 42 s instead of 15 s (ATAC embedding 2.9x faster than Signac and
  3.8x faster than scverse, was 8.2x and 10.9x). Per step: RNA load + preprocess is `cellQC-rna` + `cellRNA` (17.9 s, scverse 15.2 s).
- Label agreement with Azimuth moved slightly with the new default (ATAC AMI 0.381 -> 0.377, WNN ARI 0.217 -> 0.199, WNN AMI 0.427 -> 0.419; ATAC silhouette in the spectral
  space 0.174 -> 0.140): small, mostly lower, and about the size of the seed noise, consistent with `spectral_iters.md` (brain10k peaks Leiden ARI 0.173, 0.166, 0.157 at 30, 100, 400
  iterations). The default buys reproducible neighbours, not better labels.
- Tutorials re-run into a scratch folder (not stored): `pbmc_qc` keeps 2236 of 3638 barcodes, `brain10k_multiome` 9716 ATAC cells and 9509 shared cells, 0 errors in both.
- `like_for_like.py` (`like_for_like_cellTools.tsv`) and `stage_parity.py --scverse ../sc10k/results`: RNA gates pass; the three WNN gates that
  depend on the ATAC embedding fail with the known reason (spectral vs LSI).
- The full `vi10k` comparison (graph level, cellTools on vi10k's embeddings, WNN weights, scVI/MultiVI) is in `brain10k_vs_vi10k.ipynb` and `vi10k_compare.tsv`; all six notebooks
  (two tutorials, SnapATAC2 timing, scverse, Seurat, vi10k) were re-executed in place on this build, `bench.py` included.
