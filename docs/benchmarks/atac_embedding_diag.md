# cellSpectral-atac against TF-IDF + LSI, six labelled ATAC matrices, five seeds

Question: `cellTools` ATAC clusters sit far from the sc10k, r10k and vi10k analyses (ARI 0.44 to 0.48 against 0.59 to 0.66 between them; k=15
graph overlap 0.18 or lower). Is the cosine spectral embedding worse than LSI, or only different? Script: `atac_embedding_diag.py`, no Rust change.
LSI is Python: Signac TF-IDF method 1, randomized SVD (50), components 2:30; it reproduces the vi10k Signac LSI on brain10k at |r| >= 0.995 on
components 1 to 6. Results: `atac_embedding_diag.tsv` (long format). Cells are the ones passing the `cellQC-atac` gate; metrics use the labelled ones.

Datasets: ArchR cell-line mixes Low and High (10 cell lines, demuxlet labels), SHARE-seq brain (19 types) and skin (23 types), brain10k as 5 kb tiles and as
Cell Ranger peaks (Azimuth broad, 8 types). Embeddings: `spectral` (as written), `spectral_2_30` (first component dropped, at most 29 left), `lsi` (all features
detected in >= 5 cells, components 2:30), `lsi_top50k` (the 50000 most detected features, the spectral default), `lsi_c1` (LSI keeping component 1).
Mean over 5 seeds (embedding seed, and Leiden seed with one restart, resolution 1, k=15).

## Labels (mean over seeds)

| dataset | kNN acc: spectral / lsi / lsi_top50k | Leiden ARI: spectral / lsi / lsi_top50k | KMeans ARI: spectral / lsi / lsi_top50k |
|---|---|---|---|
| archr_Low | 0.998 / 0.992 / 0.998 | 0.939 / 0.546 / 0.874 | 0.898 / 0.892 / 0.826 |
| archr_High | 0.998 / 0.994 / 0.998 | 0.938 / 0.635 / 0.890 | 0.961 / 0.903 / 0.922 |
| shareseq_brain | 0.410 / 0.299 / 0.273 | 0.159 / 0.111 / 0.112 | 0.156 / -0.003 / 0.019 |
| shareseq_skin | 0.710 / 0.758 / 0.693 | 0.344 / 0.352 / 0.342 | 0.269 / 0.285 / 0.233 |
| brain10k (tiles) | 0.930 / 0.927 / 0.930 | 0.140 / 0.103 / 0.160 | 0.485 / 0.637 / 0.356 |
| brain10k (peaks) | 0.929 / 0.929 / 0.930 | 0.173 / 0.118 / 0.176 | 0.650 / 0.649 / 0.373 |

## Reading

- Spectral is not worse than LSI on labels. It is ahead or level in 5 of 6 datasets on kNN accuracy and Leiden ARI; skin is the exception on kNN accuracy (0.71 against 0.76),
  and brain10k tiles on KMeans ARI (0.49 against 0.64). On brain10k peaks spectral and LSI on the same 50000 features tie (Leiden ARI 0.173 / 0.176).
- Much of what separates plain LSI from spectral is feature selection, not the embedding: restricting LSI to the 50000 most detected features lifts its Leiden ARI from
  0.55 to 0.87 on ArchR Low and from 0.12 to 0.18 on brain10k peaks. Reference pipelines that keep (almost) all features are therefore at a disadvantage on these labels.
- The first component of both embeddings is the depth axis (|r| with log fragments 0.9 to 0.99). Dropping it from spectral (`spectral_2_30`) is neutral to helpful:
  silhouette against the labels rises on 5 of 6 datasets (ArchR 0.42 to 0.51, brain10k 0.20 to 0.23; SHARE-seq brain falls, -0.012 to -0.019), Leiden ARI changes by 0.02 or less.
- Graph overlap with LSI is low (k=15 kNN sets: 0.03 to 0.23 on the 'all features' LSI, 0.02 to 0.34 on top-50k, lowest on SHARE-seq brain), far below the seed-to-seed overlap of
  spectral itself (0.83 on brain10k, 0.73 to 0.90 on ArchR). The disagreement with the references is a property of the embedding, not noise. It is not evidence of lower
  quality, since the label metrics above do not favour LSI.
- Seed stability: spectral kNN overlap across seeds is 0.83 on brain10k and 0.67 on SHARE-seq brain, but 0.38 on SHARE-seq skin (LSI: 0.58). Leiden ARI still varies by
  0.003 only. Not understood; worth a look (34774 cells, 345k peaks, one subspace iteration run per seed) before anyone relies on skin kNN graphs.

## Limits

- One run per seed, labels are coarse (8 Azimuth broad types on brain10k; Leiden resolution 1 gives 20+ clusters, so ARI is low for every method) or partly noisy (SHARE-seq).
  Differences below about 0.02 to 0.03 (the seed standard deviation of Leiden ARI) should not be read.
- My LSI follows Signac. Scanpy-style TF-IDF (sc10k) gives the same space on brain10k per the sc10k report (|r| = 1.000 per component), but it was not re-checked here.
- No archival batch or donor effects are tested (single sample per dataset), and BMMC and DOGMA are not included (no ATAC count store with labels).
