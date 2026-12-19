# Dropping the first cellSpectral-atac component (depth axis), brain10k peaks

Script `spectral_drop_comp1.py`, table `spectral_drop_comp1.tsv` (long, per seed; rows with seed -1 are reference yardsticks).
Variants are column slices of one cellSpectral-atac run per seed: `spectral` (50), `spectral_2_30` (29), `spectral_2_50` (49).
Seeds 0-4, one run per seed (embedding, kNN, Leiden and WNN seeds move together), k=15, Leiden resolution 1, 9716 cells pass QC
(WNN 9509), RNA PCA 30 PCs. Mean over 5 seeds (sd in the tsv). Azimuth is 6 coarse broad classes.
Re-run after the SplitMix64 seed derivation (cellCluster restarts now use mix(seed, i)); the previous table is in git history.

| metric | spectral | 2_30 | 2_50 | references |
|---|---|---|---|---|
| ATAC: depth eta^2 of clusters | 0.623 | 0.283 | 0.284 | sc10k/r10k/vi10k 0.46/0.51/0.42 |
| ATAC: same within Azimuth class | 0.530 | 0.139 | 0.139 | 0.34/0.39/0.31 |
| ATAC: ARI vs sc10k / r10k / vi10k | 0.426 / 0.468 / 0.433 | 0.421 / 0.444 / 0.430 | 0.425 / 0.439 / 0.424 | |
| ATAC: ARI / AMI vs Azimuth | 0.166 / 0.379 | 0.172 / 0.392 | 0.195 / 0.402 | ARI 0.13-0.15 |
| ATAC: kNN overlap vs sc10k / r10k | 0.183 / 0.175 | 0.183 / 0.175 | 0.163 / 0.156 | sc10k vs r10k 0.92 |
| WNN: RNA weight mean | 0.527 | 0.483 | 0.524 | |
| WNN: RNA weight corr sc10k / r10k | 0.06 / 0.36 | 0.19 / 0.55 | 0.12 / 0.46 | |
| WNN: edge Jaccard sc10k / r10k | 0.145 / 0.171 | 0.159 / 0.192 | 0.146 / 0.179 | sc10k vs r10k 0.40 |
| WNN: ARI vs sc10k / r10k / vi10k | 0.331 / 0.368 / 0.344 | 0.399 / 0.485 / 0.436 | 0.385 / 0.445 / 0.416 | |
| WNN: ARI / AMI vs Azimuth | 0.206 / 0.421 | 0.171 / 0.407 | 0.181 / 0.410 | ARI 0.13-0.14 |
| WNN: macro-F1 broad | 0.859 | 0.854 | 0.850 | |

- Dropping component 1 does remove the depth axis from the ATAC clusters (|r| of the first column with depth 0.91 to 0.14; the share
  of depth variance the clusters explain falls from 0.62 to 0.28, below every reference's). The ATAC clusters still move away from the
  references, but less than before: ARI -0.001 to -0.029 (was -0.016 to -0.040), about one seed sd (0.01 to 0.03). Azimuth agreement
  is unchanged within noise (ARI +0.006, AMI +0.013 for 2_30). The kNN sets do not change (overlap with the references stays 0.18).
- WNN: agreement with the references rises (ARI +0.05 to +0.12, edge Jaccard +0.001 to +0.014 vs sc10k and +0.008 to +0.021 vs r10k, RNA weight correlation +0.06 to +0.19),
  Azimuth ARI/AMI fall (2_30: -0.035 / -0.014; 2_50: -0.025 / -0.011), macro-F1 falls by 0.005 to 0.009. Depth explains the same share
  of WNN clusters either way (0.26). WNN cluster count is 29 in every seed for `spectral` and 27 to 28 for the variants.
- Conclusion: direction unchanged. The ATAC cost of dropping component 1 is smaller and now within seed noise, so "moves away from the
  references" is a weak claim. The WNN gain and the Azimuth changes hold.
- Limits: seed sd of the ARIs is 0.01 to 0.03 (ATAC deltas are about one sd); Azimuth is coarse; references use TF-IDF + LSI,
  so "closer to the references" is not "more correct".
