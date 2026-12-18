# When is an auto-parameter done? Stopping rule for tuning

Written 2026-12-18 (card #44) from the December benchmarks listed below. Most `auto` rules ended opt-in or negative; this
file fixes the rule so the next one stops earlier.

## The rule

1. **Measure the floor first.** Before comparing settings, run the default with at least 3 seeds on the same input and record the
   spread of the metric (seed sd of ARI, kNN accuracy, calls). `seed_floor.py` does this for `cellCluster`
   (`seed_floor_cellTools.tsv`: pairwise Leiden ARI between seeds is 0.69-0.91, so ARI-vs-label differences of a few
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

| Parameter | Outcome | Why (rule) | Doc |
|---|---|---|---|
| `scNeighbors -k auto` | opt-in, default 15 | purity lower on every set, slower; ARI gains within noise (2) | `neighbors_k_auto.md` |
| `scCluster --resolution auto` | opt-in diagnostic, default 1.0 | shows stability, not type match (2) | `cluster_resolution_auto.md` |
| `scRNA --select-pcs asymptote` | opt-in, default 50 PCs | ARI -0.014 / -0.031 / -0.053 (2) | `scrna_pcs_hvg_auto.md` |
| `scRNA --n-hvg auto` | not implemented | opposite directions per set (3) | `scrna_pcs_hvg_auto.md` |
| `scSpectral --n-features auto` | opt-in, default 50000 | 4-6x time, kNN accuracy within 0.0005 (3) | `spectral_n_features.md` |
| `scSpectral --iters` | default 100 | ARI flat within seed noise beyond it (3) | `spectral_iters.md` |
| `scSpectral` auto n-comps | archived | loses up to 0.04 ARI, 2-6 seed sd (2) | `spectral_auto_ncomps.md` |
| `scSpectral` drop component 1 | archived | ATAC ARI -0.016 to -0.040, Azimuth unchanged (2) | `spectral_drop_comp1.md` |
| `scDoublet-amulet --min-fragments auto` | opt-in, default 500 | moves 0-5 calls, no labelled gain (3) | `doublet_auto_params.md` |
| `scDoublet --threshold estimate` | opt-in | unlabelled stores cannot be checked (3) | `doublet_validation.md` |

## Open items

- **#39 spectral branches:** already decided on 2026-12-18 (archive all four, merge nothing). Consistent with rules 3 and 4.
- **#40 doublet validation gaps:** by rule 6 there is no tuning left to do. The four gaps (amulet on deep libraries, multiome with
  truth labels, `-rna` labels that separate cell types, `--threshold estimate` on labelled data) need new labelled sets, which
  is card #10. Until those exist, `cellDoublet-*` settings stay as documented and no new auto-parameter is added.
