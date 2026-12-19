# When is an auto-parameter done? Stopping rule for tuning

Written 2026-12-18 (card #44) from the December benchmarks listed below. Most `auto` rules ended opt-in or negative; this
file fixes the rule so the next one stops earlier.

## The rule

1. **Measure the floor first.** Before comparing settings, run the default with at least 3 seeds on the same input and record the
   spread of the metric (seed sd of ARI, kNN accuracy, calls). `seed_floor.py` does this for `cellCluster`
   (`seed_floor_cellTools.tsv`: mean pairwise Leiden ARI between seeds is 0.67-0.85 after the SplitMix64 change, so ARI-vs-label differences of a few
   hundredths are noise). One run per setting is not evidence.
2. **A gain counts only above the floor.** The change must beat the default by more than 2 seed sd on at least 2 labelled sets,
   and no labelled set may lose more than 1 seed sd. Gains on some sets and losses of the same size on others
   (`--n-hvg`: up to 0.1 ARI on bmmc, opposite on shareseq) mean stop: no defensible rule exists.
   `tuning_gain_check.py FILE.tsv --baseline B --candidate C --where metric=M` applies this to a long per-seed TSV
   (columns `dataset`, `setting`, `seed`, `value`; `--dataset-col` etc. remap them) and prints gain, noise, loss or "no floor"
   per dataset and PASS or FAIL overall.
3. **Stop at the first of these.**
   - Gain within seed noise on every labelled set (`--iters` past 100; `scDoublet-rna` 10-30 PCs and ratios 1-4).
   - Gain on some sets, loss on others.
   - No labelled data that separates the classes, so the result cannot be checked (`--threshold estimate` on unlabelled stores;
     HAEC lane 3 has donor labels only).
4. **Outcome is one of three, written in the same doc as the numbers.**
   - *Default:* passes rule 2 and costs at most about 2x the time of the old default.
   - *Opt-in:* fails rule 2, still useful for a stated case. The default does not change. The doc starts with
     `Result (negative)` or says "opt-in" in the first lines.
   - *Archived:* no code on master; the branch is kept and the doc names its commit.
5. **A new parameter needs a labelled benchmark first.** Labels = cell types or genotype/species truth, at least 3 sets, at
   least 3 seeds, raw rows in a TSV next to the script. No benchmark, no flag.
6. **No second tuning round without new data.** Reopen a stopped parameter only when a new labelled set is added to `data/` (card
   #10), not by trying another variant on the same sets.

## Applied to the December results

| Parameter | Outcome | Why (rule) | Per-seed check (`tuning_gain_check.py`, baseline -> candidate) | Doc |
|---|---|---|---|---|
| `scNeighbors -k auto` | opt-in, default 15 | purity lower on every set, slower; ARI gains within noise (2) | no per-seed rows: `neighbors_k_auto.tsv` has one row per dataset and k (seed_ari column only); not re-run, no outcome would change | `neighbors_k_auto.md` |
| `scCluster --resolution auto` | opt-in diagnostic, default 1.0 | shows stability, not type match (2) | no per-seed rows: `cluster_resolution_auto.tsv` holds means over 3 seeds; not re-run | `cluster_resolution_auto.md` |
| `scRNA --select-pcs asymptote` | opt-in, default 50 PCs | ARI -0.014 / -0.031 / -0.053 (2) | no per-seed rows: `scrna_pcs_hvg_auto.tsv` holds means over 3 seeds; not re-run (all three differences are losses, the verdict could only get worse) | `scrna_pcs_hvg_auto.md` |
| `scRNA --n-hvg auto` | not implemented | opposite directions per set (3) | no per-seed rows (same TSV); not re-run | `scrna_pcs_hvg_auto.md` |
| `scSpectral --n-features auto` | opt-in, default 50000 | 4-6x time (4) | `spectral_n_features_cap.tsv`, 50000 -> `auto`, 3 seeds, 6 sets: ARI PASS (brain10k +0.193, shareseq brain +0.046, skin +0.040 gain; ArchR noise), kNN accuracy FAIL (ArchR High -0.0025, Low -0.0022, brain10k -0.0009 loss; SHARE brain +0.103, skin +0.049 gain). Outcome rests on the cost rule, not on rule 2. `auto,max=100000`: ARI PASS at 1.3-1.4x time, kNN accuracy FAIL (ArchR -0.0003 / -0.0004 loss at sd 0.0000-0.0002) | `spectral_n_features.md` |
| `scSpectral --iters` | default 100 | ARI flat within seed noise beyond it (3) | `spectral_iters.tsv`, `--setting-col key --where stage=quality --where metric=leiden_ari_labels`, 100 -> 400, 3 seeds, 4 sets: FAIL (ArchR High and brain10k peaks noise; SHARE brain -0.012 and skin -0.004 loss) | `spectral_iters.md` |
| `scSpectral` auto n-comps | archived | loses on 5 of 6 sets (2) | `tuning_stopping_rule_check.tsv` (made by `tuning_stopping_rule_check.py` from `spectral_auto_ncomps.tsv`), 50 comps -> asymptote 0.1 k, Leiden ARI, 5 seeds: FAIL (ArchR High -0.111, Low -0.312, brain10k -0.037, peaks -0.063, skin -0.040 loss; SHARE brain +0.021 noise). The doc's "up to 0.04" is the skin figure only | `spectral_auto_ncomps.md` |
| `scSpectral` drop component 1 | archived | ATAC ARI -0.016 to -0.040, Azimuth unchanged (2) | `spectral_drop_comp1.tsv`, `--dataset-col metric --setting-col variant --where path=atac`, `spectral` -> `spectral_2_50`, 5 seeds, `ari_*` metrics as the "datasets": FAIL (`ari_r10k` -0.038 loss; `ari_sc10k` -0.011 and `ari_vi10k` -0.016 noise; `ari_azimuth` +0.019 noise) | `spectral_drop_comp1.md` |
| `scDoublet-amulet --min-fragments auto` | opt-in, default 500 | moves 0-5 calls, no labelled gain (3) | no per-seed rows: `doublet_auto_params.md` reports calls per dataset from one run, no TSV; not re-run | `doublet_auto_params.md` |
| `scDoublet --threshold estimate` | opt-in | precision falls on every lane where it changes the calls; F1 gain only where the true rate is far above 6% (3) | `doublet_haec_lanes.tsv`, `auto` -> `estimate`, 3 seeds, HAEC lanes 1-7 x RNA, ATAC, multiome (21 rows): F1 PASS (17 gain, 4 noise), recall PASS, precision FAIL (17 loss, 4 noise; -0.08 to -0.36). `doublet_kang_pbmc.tsv`, 3 seeds, 5 Kang lanes: F1 FAIL (2 gain, 1 loss, 2 noise), precision FAIL (4 loss, 1 noise), recall PASS (4 gain, 1 noise). The ArchR runs in `doublet_validation.md` have one seed each, no per-seed rows | `doublet_haec_lanes.md`, `doublet_kang_pbmc.md` |

## State of cards #39 and #40

- **#39 spectral branches:** the four branches are archived and nothing is merged (rules 3 and 4): `analysis/spectral-auto-ncomps` (203cec8), `analysis/spectral-drop-comp1` (a272070), `analysis/spectral-iters` (a32db34, the commit `spectral_iters.md` cites) and `analysis/spectral-skin-seed` (16e6948). `adRn-s/spectral-n-features-cap` (42011f6) holds the n-features cap.
- **#40 doublet validation gaps:** amulet on deep libraries is closed with a negative result (`doublet_amulet_depth.md`), multiome on seven HAEC lanes (`doublet_haec_lanes.md`) and `--threshold estimate` on HAEC lanes 1-7 are run with 3 seeds, and `-rna` with cell-type labels is closed with the Kang 2018 PBMC set (`doublet_kang_pbmc.md`). No `cellDoublet-*` default changed.
