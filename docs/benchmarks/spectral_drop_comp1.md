# Dropping the first cellSpectral-atac component (depth axis), brain10k peaks

Script `spectral_drop_comp1.py`, table `spectral_drop_comp1.tsv` (long, per seed; rows with seed -1 are reference yardsticks).
Variants are column slices of one cellSpectral-atac run per seed: `spectral` (50), `spectral_2_30` (29), `spectral_2_50` (49).
Seeds 0-4, one run per seed (embedding, kNN, Leiden and WNN seeds move together), k=15, Leiden resolution 1, 9716 cells pass QC
(WNN 9509), RNA PCA 30 PCs. Mean over 5 seeds (sd in the tsv). Azimuth is 6 coarse broad classes.

| metric | spectral | 2_30 | 2_50 | references |
|---|---|---|---|---|
| ATAC: depth eta^2 of clusters | 0.586 | 0.284 | 0.284 | sc10k/r10k/vi10k 0.46/0.51/0.42 |
| ATAC: same within Azimuth class | 0.489 | 0.139 | 0.139 | 0.34/0.39/0.31 |
| ATAC: ARI vs sc10k / r10k / vi10k | 0.442 / 0.480 / 0.443 | 0.427 / 0.440 / 0.418 | 0.432 / 0.442 / 0.427 | |
| ATAC: ARI / AMI vs Azimuth | 0.171 / 0.383 | 0.167 / 0.389 | 0.191 / 0.400 | ARI 0.13-0.15 |
| ATAC: kNN overlap vs sc10k / r10k | 0.183 / 0.175 | 0.183 / 0.175 | 0.163 / 0.156 | sc10k vs r10k 0.92 |
| WNN: RNA weight mean | 0.527 | 0.483 | 0.525 | |
| WNN: RNA weight corr sc10k / r10k | 0.06 / 0.36 | 0.19 / 0.55 | 0.12 / 0.46 | |
| WNN: edge Jaccard sc10k / r10k | 0.145 / 0.171 | 0.159 / 0.192 | 0.146 / 0.179 | sc10k vs r10k 0.40 |
| WNN: ARI vs sc10k / r10k / vi10k | 0.337 / 0.373 / 0.350 | 0.400 / 0.484 / 0.436 | 0.377 / 0.450 / 0.413 | |
| WNN: ARI / AMI vs Azimuth | 0.201 / 0.419 | 0.170 / 0.406 | 0.193 / 0.417 | ARI 0.13-0.14 |

- Dropping component 1 does remove the depth axis from the ATAC clusters (|r| of the first column with depth 0.91 to 0.14; the share
  of depth variance the clusters explain halves, to below every reference's), but the ATAC clusters move away from the references
  (ARI -0.016 to -0.040) and Azimuth agreement is unchanged. The kNN sets do not change (overlap with the references stays 0.18).
- WNN: agreement with the references rises (ARI +0.06 to +0.11, edge Jaccard +0.014 to +0.021, RNA weight correlation +0.13 to +0.20),
  Azimuth ARI/AMI fall (-0.031 / -0.013), macro-F1 is flat. Depth explains the same share of WNN clusters either way (0.26).
- Limits: seed sd of the ARIs is 0.02 to 0.04 (ATAC deltas are within about one sd); Azimuth is coarse; references use TF-IDF + LSI,
  so "closer to the references" is not "more correct".
