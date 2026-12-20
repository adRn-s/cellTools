# Seed-affected benchmarks, re-run after the SplitMix64 derivation

Master release binaries of 2026-12-19, shared node (timings noisy, not compared). Old = committed results before the change. Mean pairwise ARI between seeds unless stated. Details and caveats: `seed_derivation_note.md`.

## seed_floor.py (`seed_floor_cellTools.tsv`)

| modality | setting | old | new |
|---|---|---|---|
| rna | default (restarts 10, seeds 0,10..40) | 0.9069 | 0.8517 |
| rna | single (restarts 1, seeds 0..4) | 0.7103 | 0.7146 |
| atac | default | 0.7283 | 0.7133 |
| atac | single | 0.6881 | 0.6695 |
| wnn | default | 0.7607 | 0.7350 |
| wnn | single | 0.6903 | 0.6840 |

Contiguous seeds 0..4 at restarts 10 (not committed): rna 0.8448, atac 0.7692, wnn 0.6979. The old binary was not re-run, so the old contiguous inflation is not shown directly. RNA default 0.85 sits between A (0.64) and R (0.97); ATAC default 0.71 is above A (0.54) and R (0.69). Conclusion: the old default floor was optimistic for RNA (-0.055); the others moved less than 0.03.

## like_for_like.py (`like_for_like_cellTools.tsv`, "def" setting)

| row | old | new |
|---|---|---|
| A-emb rna k20 seed mean | 0.8722 | 0.8900 |
| A-emb atac k20 seed mean | 0.7708 | 0.7956 |
| A-emb wnn k20 seed mean (min) | 0.6417 (0.4932) | 0.6914 (0.5660) |
| own-emb rna k20 seed mean | 0.8972 | 0.8429 |
| own-emb rna k15 seed min | 0.8228 | 0.6927 |
| own-emb atac k20 seed mean (min) | 0.8218 (0.7756) | 0.7528 (0.6255) |
| own-emb wnn k20 seed mean | 0.8774 | 0.8905 |
| k20 vs k15, own rna / atac | 0.9015 / 0.8401 | 0.8908 / 0.8690 |

Conclusion: own-embedding floors dropped (old floor optimistic); A-embedding floors rose slightly, so there is no uniform direction. ARI vs R/A moves both ways within about 0.08. Graph-overlap and reference rows are identical. The `single` (restarts 1) rows changed as well.

## bench_pipeline.py, vi10k_compare.py, spectral_drop_comp1.py

| metric | old | new |
|---|---|---|
| pipeline RNA clusters | 30 | 31 |
| pipeline RNA ARI vs Azimuth | 0.1902 | 0.1795 |
| pipeline multiome ARI | 0.1987 | 0.2099 |
| vi10k_compare RNA k15 seed ARI | 0.8923 | 0.8575 |
| vi10k_compare RNA k20 seed ARI | 0.8722 | 0.8900 |
| vi10k_compare ATAC k15 / k20 seed ARI | 0.7764 / 0.7708 | 0.7801 / 0.7956 |
| vi10k_compare RNA ARI vs vi10k | 0.5712 | 0.5846 |
| spectral_drop_comp1 ATAC depth eta2 | 0.586 | 0.623 |
| spectral_drop_comp1 ATAC ARI vs references (spectral 2_30) | -0.016..-0.040 | -0.001..-0.029 |
| spectral_drop_comp1 WNN ARI gain vs references | +0.06..+0.11 | +0.05..+0.12 |

Conclusion: dropping component 1 still lowers ATAC agreement with the references, but by about one seed SD (0.01 to 0.03), so the "moves away from references" claim is weaker (`spectral_drop_comp1.md` rewritten). The WNN gain and the Azimuth drop still hold.

## cluster_resolution_auto.py

SHARE-seq stores rebuilt from `data/shareseq/zarr` (default `scSpectral` embedding, QC gates off, exact k=15 graph, labels from `rna.bc`). BMMC and brain10k stores rebuilt with fresh exact k=15 graphs; BMMC ATAC uses `ATAC_lsi_red[:, :37]` (columns 38 and 39 are NaN-padded) on all 69,249 cells, so its old numbers (embedding not documented) are only indicative. The committed `.tsv`/`.md` have all new rows.

| dataset | setting | ARI old -> new | stability old -> new |
|---|---|---|---|
| ss_brain | 1.0 | 0.1952 -> 0.1940 | 0.8546 -> 0.8402 |
| ss_brain | auto | 0.1359 -> 0.1505 | 0.8003 -> 0.7782 |
| ss_skin | 1.0 | 0.3409 -> 0.3412 | 0.9133 -> 0.9195 |
| ss_skin | auto | 0.3419 -> 0.3412 | 0.9144 -> 0.9195 |
| bmmc_rna | 1.0 | 0.1938 -> 0.1865 | 0.9559 -> 0.9796 |
| bmmc_rna | auto | 0.1946 -> 0.2057 | 0.7125 -> 0.7231 |
| bmmc_atac | 1.0 | 0.2759 -> 0.1672 | 0.9218 -> 0.9449 |
| bmmc_atac | auto | 0.2330 -> 0.1770 | 0.9190 -> 0.6482 |
| b10k_rna | 1.0 | - | 0.8587 -> 0.7748 |
| b10k_rna | auto | - | 0.9011 -> 0.9871 |
| b10k_atac | 1.0 | - | 0.6733 -> 0.6858 |
| b10k_atac | auto | - | 0.9911 -> 0.9867 |

Conclusion unchanged: auto does not beat 1.0 against labels (worse on brain, equal on skin, +0.01 to +0.02 on BMMC with a different resolution per seed), is less stable on brain and BMMC, more stable only on unlabelled brain10k (it picks the coarse 0.2), and is 2.5-5.6x slower. It stays an opt-in diagnostic.
