# Doublet tools

Reference for `cellDoublet` (dispatcher), `cellDoublet-rna`, `cellDoublet-atac`, `cellDoublet-amulet` and `cellDoublet-multiome`: purpose, inputs, outputs, every flag with its default, the auto settings, the threshold rules and the caveats. The README has a short summary of each tool. Measured numbers are in [benchmarks/doublet_validation.md](benchmarks/doublet_validation.md) and [benchmarks/doublet_auto_params.md](benchmarks/doublet_auto_params.md).

Contents: [cellDoublet](#scdoublet-dispatcher), [cellDoublet-rna](#scdoublet-rna), [cellDoublet-atac](#scdoublet-atac), [cellDoublet-amulet](#scdoublet-amulet), [cellDoublet-multiome](#scdoublet-multiome), [Shared settings](#shared-settings-of-the-matrix-tools-scdoublet-rna-and-scdoublet-atac).

## cellDoublet (dispatcher)

Python dispatcher that picks the doublet algorithm from its inputs.

Inputs: each `-i` is an AnnData Zarr.
- A store with `layers/counts` and `var/highly_variable` is an cellRNA store: `cellDoublet-rna`.
- Any other store is an ATAC count matrix: `cellDoublet-atac`, or `cellDoublet-amulet` with `--atac-method amulet --fragments FILE`.
- One RNA plus one ATAC store of the same cells runs both independently, then `cellDoublet-multiome` (`--mode any|both|rank`), and splits both original stores by the combined call.

Outputs:
- One input: `-o` is the kept store.
- Two inputs: `-o` is a directory with `rna.zarr`, `atac.zarr`, their `*.doublets.zarr`, `multiome.tsv` and `per_modality/`.

Flags:
- `--modality rna|atac` overrides the detection.
- `--mode any|both|rank`: the `cellDoublet-multiome` mode (two inputs).
- `--atac-method amulet` with `--fragments FILE`: use `cellDoublet-amulet` for the ATAC store.
- Common flags are forwarded to the tools: `--threshold`, `--n-neighbors`, `--expected-doublet-rate`, `--seed`, `-p`, `--q-threshold`, and `--min-fragments` for amulet. Others go through `--rna-args` / `--atac-args`.

Caveat: 10x `.h5`, `.h5mu` and fragments files given as `-i` are refused with a hint.

## cellDoublet-rna

Rust (`cellDoublet-rna-rs`). Scrublet-style doublet detection on the `cellRNA` Zarr. It needs `layers/counts`, `var/highly_variable` and `X = log1p(counts / total * target_sum)` as written by `cellRNA`.

Method: sums the raw counts of random cell pairs (`--sim-ratio`), normalises like the store, scales with the observed cells' HVG statistics, projects into a PCA fitted on the observed cells (`--n-pcs`), and scores every cell by its fraction of simulated neighbours, with Scrublet's `--expected-doublet-rate` adjustment. Exact kNN, so the result is deterministic for a fixed `--seed` and `-p`.

Outputs:
- `<output>` holds the kept cells (cells above the threshold are removed).
- `<output stem>.doublets.zarr` holds the removed ones (always written; zero cells if none). Both have obs `doublet_score` and `predicted_doublet`.
- `<stem>.doublet_scores.tsv` covers all cells.
- `<stem>.doublet_hist.tsv` has the score histograms.
- With an auto `--n-pcs`, `<stem>.pca_stats.tsv`.
- `obsp` graphs of the input are not carried over (stale after dropping cells).

Flags (`-i` input cellRNA zarr, `-o` output zarr with the kept cells; sidecars use its stem):

| flag | default | meaning |
|---|---|---|
| `--sim-ratio` | `auto` | simulated doublets per observed cell: a number (the former default was 2) or `auto` |
| `--sim-reliability` | 0.95 | `--sim-ratio auto`: target split-half reliability (Spearman-Brown) |
| `--expected-doublet-rate` | 0.06 | expected fraction of doublets among the observed cells (Scrublet's `expected_doublet_rate`) |
| `--n-neighbors` | `auto` | neighbours per observed cell: a number or `auto` |
| `--k-criterion` | `logloss` | `--n-neighbors auto`: `logloss`, `auc`, `aic`, `bic` |
| `--threshold` | `auto` | `auto`, `valley`, `expected`, `estimate` or a number |
| `--n-pcs` | `auto-ensemble` | PCs for the kNN space: a number (the former default was 30), `auto-ensemble[:TAU]`, `auto-asymptote[:TAU]`, `auto-elbow`, `auto-jackstraw` |
| `--max-pcs` | 50 | PCs fitted before cutting at the auto choice (auto modes only; clamped to min(n_cells, n_hvg) - 1) |
| `--jackstraw-replicates` | 100 | JackStraw permutation replicates (`--n-pcs auto-jackstraw`) |
| `--jackstraw-prop` | 0.01 | JackStraw: fraction of HVGs permuted per replicate |
| `--jackstraw-alpha` | 0.05 | JackStraw: per-PC significance cut-off (KS p) |
| `--target-sum` | inferred from `X` and `layers/counts` | normalisation target sum of the store |
| `--scale-max` | 10 | clip of the scaled values |
| `--seed` | 0 | seed for the doublet pair simulation |
| `--n-hvg` | unset | re-select this many HVGs from `layers/counts` instead of the store's `var/highly_variable` (setting this or any `--hvg-*` flag; default method `loess_variance`, 2000 genes) |
| `-p`, `--threads` | 4 | threads |
| `--hvg-*` | | HVG selection, same meaning as in `cellRNA` (below) |

HVGs: by default the store's `var/highly_variable` is used. `--n-hvg` or any `--hvg-method/--hvg-preset/--hvg-*` flag (same meaning as in `cellRNA`) re-selects the HVGs from `layers/counts` for the simulation instead. Without any `--hvg-*` flag the run is `seurat_v3` (identical to previous releases). The flags:
- `--hvg-preset seurat_v3|seurat|cell_ranger|pearson_residuals`: a bundle of `--hvg-method` and its parameters. `seurat_v3` = loess_variance, span 0.3 (Seurat `vst`, scanpy `seurat_v3`, scvi-tools / MultiVI; the default); `seurat` = binned_dispersion, 20 equal-width bins, z-score, log scale (scanpy `seurat`, Seurat `disp`); `cell_ranger` = binned_dispersion, 20 percentile bins, median/MAD, linear scale; `pearson_residuals` = pearson_residuals, theta 100. Explicit `--hvg-*` flags override the bundle.
- `--hvg-method loess_variance|binned_dispersion|pearson_residuals`: `loess_variance` is the variance of loess-standardized clipped raw counts; `binned_dispersion` the dispersion of the log-normalized data normalized within mean bins; `pearson_residuals` the variance of analytic Pearson residuals of the raw counts.
- `--hvg-span` (loess_variance, 0.3).
- `--hvg-n-bins` (binned_dispersion, 20), `--hvg-binning width|quantile` (default width), `--hvg-disp-norm zscore|mad` (default zscore; MAD scaled by 1/0.6745), `--hvg-scale log|linear` (default log).
- Cutoff mode (binned_dispersion): `--hvg-min-mean` (0.0125), `--hvg-max-mean` (3), `--hvg-min-disp` (0.5). Any of the three switches from "top `--n-hvg`" to cutoff selection and `--n-hvg` is then ignored; unset cutoffs take their default. `--hvg-max-genes` caps the number of genes (best normalized dispersion first).
- `--hvg-theta` (pearson_residuals, 100; inf = Poisson).
- `--hvg-batch-file`: TSV `barcode<TAB>batch` (optional header starting with `barcode`; every kept cell needs a label) for per-batch selection; not combinable with cutoff mode.

## cellDoublet-atac

Rust (`cellDoublet-atac-rs`). The same Scrublet scheme on an ATAC tile/peak Zarr (raw counts in `X`, as written by `cellCountMatrix-atac`). Doublets are simulated as sums of random cell pairs and scored in the LSI space of the observed cells. It uses only the count matrix, so it runs before QC, spectral embedding or clustering.

Outputs, the kNN, the Bayesian score, `--threshold` rules, `--n-neighbors auto` and `obsp` handling are those of `cellDoublet-rna`. Exact kNN, deterministic for a fixed `--seed` and `-p`. Cells with an `X` row sum below `--min-counts` are not scored: they stay in `<output>` with a NaN score.

Flags (`-i` input zarr from `cellCountMatrix-atac`, `-o` output zarr with the kept cells):

| flag | default | meaning |
|---|---|---|
| `--sim-ratio` | `auto` | simulated doublets per scored cell: a number or `auto` (as in `cellDoublet-rna`) |
| `--sim-reliability` | 0.95 | as in `cellDoublet-rna` |
| `--expected-doublet-rate` | 0.06 | expected fraction of doublets among the scored cells |
| `--n-neighbors` | `auto` | a number or `auto` |
| `--k-criterion` | `logloss` | as in `cellDoublet-rna` |
| `--threshold` | `auto` | `auto`, `valley`, `expected`, `estimate` or a number |
| `--n-pcs` | `auto-ensemble` | LSI components (after dropping the first): a number, `auto-ensemble[:TAU]`, `auto-asymptote[:TAU]`, `auto-elbow` |
| `--max-pcs` | 20 | LSI components fitted before cutting at the auto choice |
| `--min-counts` | 1000 | cells with an `X` row sum below this are not scored |
| `--n-features` | `auto` | features for the LSI: a number or `auto[:F]` (the former default was 50000) |
| `--filter-quantile` | 0.005 | drop this fraction of the least and most accessible features (the `cellSpectral-atac` selection) |
| `--seed` | 0 | seed for the pair simulation and the randomised SVD |
| `-p`, `--threads` | 4 | threads |

Auto settings specific to ATAC:
- `--n-pcs auto-ensemble[:TAU]`: the `auto-asymptote` choice k, scored again at 2k and 4k (capped at `--max-pcs`) with the Bayesian scores averaged. No single PC count is best on every dataset (the best is 5 on one HAEC lane and 20-30 on another), and the ensemble beat the plain scree choice on all five labelled stores. `auto-elbow` and `auto-asymptote[:TAU]` are as in `cellDoublet-rna`, fitting `--max-pcs` 20 LSI components: the same choices and AP as 50 on the labelled stores at 20-35% less time; stderr says how many were used.
- `--n-features auto[:F][,max=N]`: the number of features detected in at least the fraction F (default 0.005) of the scored cells, clamped to 10000-1000000 (508k / 207k / 173k tiles on three cell-line sets, 130k = all peaks on brain10k). The count scales with the feature space and the number of cells, which a fixed 50000 does not. `,max=N` (opt-in) lowers it to N; the stderr line then says whether the ceiling applied (average precision against 50000 and `auto`: [benchmarks/spectral_n_features.md](benchmarks/spectral_n_features.md)).
- `--sim-ratio auto` and `--k-criterion` are those of `cellDoublet-rna`.

Effect of the autos: on the three demuxlet-labelled stores the four autos together raised average precision from 0.387 / 0.703 / 0.686 to 0.418 / 0.816 / 0.795 at about twice the runtime. These four autos are now the defaults of both matrix tools. `--n-pcs 30 --n-features 50000 --sim-ratio 2 --n-neighbors <k0>` reproduces the old behaviour; `cellDoublet-amulet --min-fragments` stays 500 (see [benchmarks/doublet_auto_params.md](benchmarks/doublet_auto_params.md)).

Caveat, the 6% fallback: the 6% rate is conservative. On genotype-labelled cell-line mixes (25-34% doublets) it gave precision about 0.99 but recall 0.15-0.25. If you know your loading rate, pass `--threshold expected --expected-doublet-rate R`; without one, use `--threshold estimate` (see below; [benchmarks/doublet_validation.md](benchmarks/doublet_validation.md)).

## cellDoublet-amulet

Rust (`cellDoublet-amulet-rs`). AMULET-style ATAC doublet detection (Thibodeau et al. 2021) from a `fragments.tsv[.gz]` (10x format, must be sorted by chromosome) of the cells in an ATAC Zarr (`-i`, barcodes = `obs_names`; only barcodes in the store are read). Independent of `cellDoublet-atac`: it reads fragments, not the matrix.

Method: a diploid singlet has no locus covered by three or more fragments, so it counts, per cell, the autosomal loci with coverage >= 3 (fragments up to `--max-fragment-length` are used; `--blacklist BED` drops fragments in repeats or blacklisted regions) and compares with a null whose mean scales with the cell's fragment count (`ln mu = a + b ln n`, fitted without the strongest outliers, so doublets do not inflate it). It calls Benjamini-Hochberg q <= `--q-threshold`.

Outputs: the same stores as `cellDoublet-atac` (`<output>` kept cells, `<output stem>.doublets.zarr` removed cells, always written; `<stem>.doublet_scores.tsv` with barcode, `doublet_score` = -log10 p, `predicted_doublet`) plus `<stem>.doublet_overlaps.tsv` (per cell: fragments, overlap loci, expected loci, p, q).

Flags (`-i` input zarr, `-f/--fragments` fragments file, `-o` output zarr):

| flag | default | meaning |
|---|---|---|
| `--q-threshold` | 0.01 | call doublets at BH q <= this |
| `--min-fragments` | 500 | cells with fewer counted fragments are not scored (they stay in `<output>` with a NaN score): a number or `auto` |
| `--min-expected-loci` | 1 | `--min-fragments auto`: minimum expected overlap loci of a scored cell |
| `--max-fragment-length` | 900 | ignore fragments longer than this (bp) |
| `--null` | `auto` | distribution of the locus count under the null: `auto`, `poisson` (variance = mean), `nb2` (variance = mean + phi mean^2), `nb1` (quasi-Poisson, variance = mean (1 + d)) |
| `--trim` | 0.9 | fraction of non-outlier cells (lowest Pearson residual) used to fit the dispersion, in (0, 1] |
| `--dispersion` | estimated | fix the dispersion (phi for nb2, d for nb1) instead of estimating it |
| `--blacklist` | none | BED of regions to ignore (fragments overlapping them are dropped) |

`--min-fragments auto`: scores only the cells whose expected overlap loci under the fitted null reach `--min-expected-loci` (default 1). The null is fitted on the scored cells and the scored cells follow from the null, iterated from all cells with a fragment until the set is stable (at most 10 rounds; stderr gives the count and the smallest scored depth). A cell that expects almost no loci cannot add evidence and, in sparse data (SHARE-seq: about 1000 of 1370 cells expect < 0.5 loci), only dilutes the Benjamini-Hochberg correction; the price is that shallow cells with a few overlap loci are no longer judged (numbers in [benchmarks/doublet_auto_params.md](benchmarks/doublet_auto_params.md)). An integer `--min-fragments` works as before and stays the default, so existing runs do not change.

Null: the default `--null auto` compares Poisson, nb2 and nb1 by AIC on the non-outlier cells. `--trim` is the fraction of cells used for the dispersion fit (default 0.9, stable for 0.8-0.95; values below about 0.7 inflate the dispersion and under-call, see [benchmarks/doublet_validation.md](benchmarks/doublet_validation.md)). Measured numbers: [benchmarks/doublet_auto_params.md](benchmarks/doublet_auto_params.md).

Caveat, **needs deep libraries**: on genotype-labelled 10x scATAC cell lines (5-7k fragments per cell, median 0 overlap loci) its AUC is 0.57 and on a multiome lane 0.53, against 0.85-0.87 for `cellDoublet-atac` on the cell lines ([benchmarks/doublet_validation.md](benchmarks/doublet_validation.md)). Use `cellDoublet-atac` by default and AMULET only on deeper data.

## cellDoublet-multiome

Rust (`cellDoublet-multiome-rs`). Combines the `<stem>.doublet_scores.tsv` of `cellDoublet-rna` and `cellDoublet-atac` (`--rna-scores`, `--atac-scores`), joined on barcode; nothing is recomputed from counts and no downstream result is used.

Flags:
- `--mode any|both|rank` (default `any`): `any` flags cells called by either tool with its own threshold, `both` only cells called by both, `rank` the top `--expected-doublet-rate` fraction of the mean within-modality score rank.
- `--expected-doublet-rate` (default 0.06): the fraction flagged in `--mode rank`.
- `--rna-store/--rna-output` and `--atac-store/--atac-output`: each store is split into kept cells (`<output>`) and `<stem>.doublets.zarr` by the same call, so both modalities drop the same barcodes; obs `doublet_score` is the mean within-modality rank and `predicted_doublet` the combined call.

A cell missing or unscored in one modality is judged by the other alone.

Validation status: the combined modes have not been validated against trustworthy labels. The only multiome set with genotype labels (HAEC lane 3) has labels that look unreliable, and every modality scored AUC about 0.55 there. Each per-modality tool is validated separately; see "Validation status and known gaps" in [benchmarks/doublet_validation.md](benchmarks/doublet_validation.md).

Output: `-o` is the combined per-cell TSV (barcode, both scores and flags, `combined_rank`, `predicted_doublet`).

## Shared settings of the matrix tools (cellDoublet-rna and cellDoublet-atac)

### `--threshold`

- `auto` (default): takes the minimum between the two modes of the simulated scores. When they are not clearly bimodal (continuous populations such as brain nuclei usually are not: the simulated doublets then have no separate mode) it falls back to the `expected` rule and says so on stderr (`NOTE --threshold auto: no valley ... FELL BACK to the expected-doublet-rate rule`). The summary line names the rule used: `auto: valley` or `auto: expected-rate fallback, no valley`.
- `valley`: the old strict behaviour; fails, printing a score summary, when there is no valley.
- `expected`: flags the top `--expected-doublet-rate` fraction (ties at the cut are not flagged).
- `estimate`: opt-in, both matrix tools. Flags the top 2 x fraction of observed scores above the median simulated score (never below `--expected-doublet-rate`). F1 0.60 against 0.30-0.37 at 6% on the two cell-line mixes; falls back to 6% when the estimate exceeds 35%; over-calls on libraries without doublets, hence not the `auto` default ([benchmarks/doublet_validation.md](benchmarks/doublet_validation.md)).
- a number: the score cut-off.

The 6% fallback under-calls on high-doublet loadings (see the caveat under `cellDoublet-atac`).

### `--n-neighbors auto` (both matrix tools)

The Scrublet default k0 = round(0.5 sqrt(n_cells)) is compared with 0.18, 0.25, 0.35, 0.5, 0.7, 1.4, 2, 2.8 and 4 x k0 (adjusted count capped at 1200) by `--k-criterion`:
- `logloss` (default): the leave-one-out log-loss of the label "simulated" among the stacked observed + simulated cells under the kNN probability (c+1)/(k+2) (proper scoring rule, no hold-out needed).
- `aic` / `bic`: the in-sample deviance plus 2 or ln(N) times the kNN's effective number of parameters N/(k+1).
- `auc`: the held-out AUC of half of the simulated doublets against the observed cells scored on the other half (needs a second kNN).

The smallest criterion wins; a candidate within 1 unit (delta AIC 2) of the best is as good and the one closest to k0 is kept. One wide kNN serves the grid and the final scores; deterministic; the table goes to stderr and a note says when the choice sits on a grid edge. On cells with demuxlet labels the log-loss and AIC picks gave the best average precision, BIC over-smoothed, `auc` was close behind ([benchmarks/doublet_auto_params.md](benchmarks/doublet_auto_params.md)). A number fixes k.

### `--n-pcs auto-*`

- `auto-asymptote[:TAU]`: the elbow plot read by eye: the first PC whose singular value is within TAU (default 0.1) of the height above the scree plateau (median of the last quarter of the `--max-pcs` fitted PCs).
- `auto-elbow`: the chord elbow.
- Both keep at least 3 PCs (a plateau right after a dominant first component, as in species or cell-line mixes, would leave a one-dimensional space).
- `auto-ensemble[:TAU]` (default): the `auto-asymptote` choice k scored again at 2k and 4k, scores averaged.
- `cellDoublet-rna` also has `auto-jackstraw`. The `auto-asymptote`, `auto-elbow` and `auto-jackstraw` modes fit `--max-pcs` (50 for RNA, 20 for ATAC) PCs, cut at the choice and write `<stem>.pca_stats.tsv`.

### `--sim-ratio auto`

Scores the observed cells against the observed cells plus each half of a ratio-1 simulation (default k0), takes the Spearman correlation of the two score vectors and applies the Spearman-Brown prophecy to find the ratio at which the scores reach `--sim-reliability` (default 0.95), clamped to [1, 4] and rounded up to 0.5. Extra pairs are simulated from the same seeded stream, so the result is deterministic. A number fixes the ratio.
