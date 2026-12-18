# `scDoublet-amulet` by fragment depth

Question: does AMULET work on deep libraries, where the 5 kb tiles overlap more? Data (not committed): ArchR cell-line mixes High and Low
(GSE162690, hg19, demuxlet labels) and HAEC multiome lanes 1-7 (GSE228428, hg38, demuxlet labels). Script `doublet_amulet_depth.py`, results
`doublet_amulet_depth.tsv`. Labels only score the output.

Setup: 5 kb tiles from the fragments, then `scDoublet-amulet -f <fragments> --blacklist <bed>` with default q. ArchR cells are the barcodes with
>= 3000 / 10000 / 20000 fragments (`archr/*.fragcounts.tsv`); HAEC cells are the filtered barcodes, and the deeper subsets are the barcodes with
>= 10000 / 20000 counted fragments of that first run. Each cut-off is its own run (the null is refitted on its cells). The blacklist is the ArchR
hg19 BED for ArchR and ENCODE blacklist v2 (Boyle-Lab) for HAEC. AMULET is deterministic and has no seed: one value per cell, so there is no
per-seed TSV and `tuning_gain_check.py` does not apply; no default is changed.

## AUC / AP per cut-off (n cells, calls)

AP of a random ranking equals the DBL fraction of the scored cells (first column, for the full set).

| dataset (DBL fraction) | all cells | >= 10000 | >= 20000 |
|---|---|---|---|
| archr_Low (25%) | 0.573 / 0.30 (8197, 12) (>= 3000) | 0.588 / 0.50 (1228, 0) | 0.579 / 0.61 (61, 0) |
| archr_High (34%) | 0.577 / 0.38 (13747, 20) (>= 3000) | 0.593 / 0.51 (3608, 7) | 0.627 / 0.65 (638, 2) |
| haec_lane1 (67%) | 0.570 / 0.72 (3249, 0) | 0.587 / 0.71 (2877, 0) | 0.593 / 0.71 (2626, 0) |
| haec_lane2 (61%) | 0.540 / 0.64 (5706, 0) | 0.572 / 0.64 (4809, 0) | 0.596 / 0.66 (3685, 0) |
| haec_lane3 (35%) | 0.530 / 0.38 (6581, 3) | 0.599 / 0.49 (1791, 1) | 0.595 / 0.74 (381, 0) |
| haec_lane4 (26%) | 0.494 / 0.25 (5036, 1) | 0.528 / 0.23 (3871, 0) | 0.558 / 0.29 (1439, 0) |
| haec_lane5 (28%) | 0.520 / 0.28 (5152, 1) | 0.568 / 0.29 (3342, 0) | 0.571 / 0.49 (1142, 0) |
| haec_lane6 (37%) | 0.522 / 0.39 (4810, 0) | 0.554 / 0.40 (2461, 1) | 0.620 / 0.61 (573, 1) |
| haec_lane7 (37%) | 0.509 / 0.36 (4666, 0) | 0.528 / 0.36 (3481, 0) | 0.524 / 0.44 (1070, 0) |

## AUC per band of counted fragments (n cells), scored from the run with the lowest cut-off

| dataset | < 5000 | 5000-10000 | 10000-20000 | >= 20000 |
|---|---|---|---|---|
| archr_Low | 0.501 (3237) | 0.536 (3869) | 0.579 (1043) | 0.573 (48) |
| archr_High | 0.505 (4775) | 0.544 (5570) | 0.576 (2822) | 0.625 (580) |
| haec_lane1 | 0.515 (184) | 0.520 (188) | 0.519 (251) | 0.593 (2626) |
| haec_lane2 | 0.478 (610) | 0.490 (287) | 0.498 (1124) | 0.596 (3685) |
| haec_lane3 | 0.494 (1599) | 0.486 (3191) | 0.556 (1410) | 0.587 (381) |
| haec_lane4 | 0.505 (714) | 0.538 (451) | 0.490 (2432) | 0.554 (1439) |
| haec_lane5 | 0.474 (820) | 0.481 (990) | 0.500 (2200) | 0.572 (1142) |
| haec_lane6 | 0.490 (993) | 0.512 (1356) | 0.503 (1888) | 0.624 (573) |
| haec_lane7 | 0.505 (662) | 0.482 (523) | 0.507 (2411) | 0.520 (1070) |

## Findings

- AUC rises with depth in all 9 libraries (band < 5000 ~0.47-0.52, band >= 20000 0.52-0.63) but stays low: the best value is 0.627 (ArchR High,
  >= 20000 fragments, 638 cells), next 0.624 (HAEC lane 6, 573 cells) and 0.620 (lane 6 cut-off >= 20000).
- AMULET calls almost nothing at its q threshold: 0-20 cells per run, at most 2 of 359 true doublets at >= 20000 on ArchR High
  (recall <= 0.006). Precision is meaningless at these counts (0-3 calls on HAEC).
- At >= 20000 fragments AP is above the DBL fraction of that subset in 8 of 9 libraries, by 0.02-0.15 (ArchR Low 0.61 vs 0.46, High 0.65 vs 0.56;
  HAEC lane 7 0.44 vs 0.46 is below). The ranking carries a little signal, too weak to call doublets here. Depth is not what limits it: the deep
  ArchR High subset still ranks at 0.63.
- `scDoublet-atac` on HAEC lane 3 and the ArchR sets is in `doublet_validation.md` for comparison.

## Not verified

- Only heterotypic doublets are labelled. HAEC demuxlet labels have no same-donor doublets (about 17% of true doublets with 6 donors); lane 3's
  35% DBL fraction and lane 1's 67% are unexplained. ArchR labels have no homotypic doublets. AUC against these labels may under- or overstate it.
- ArchR Low >= 20000 has 61 cells (28 DBL) and Low band >= 20000 48 cells: AUC there is noisy. No confidence intervals.
- One run per setting (no seeds, no resampling). Whether a different tile size or the peak matrix changes the picture is untested.
- The HAEC deeper subsets are cut on the counted fragments of the first run; no run with fragments from a different library prep.
