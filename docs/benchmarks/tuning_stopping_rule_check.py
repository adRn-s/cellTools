#!/usr/bin/env python
"""Per-seed table for the one row of tuning_stopping_rule.md that needs a derived TSV.

`scSpectral` auto n-comps: spectral_auto_ncomps.tsv holds Leiden ARI per (dataset, k, seed); the asymptote choice k differs per dataset
(table "k chosen" in spectral_auto_ncomps.md). This writes tuning_stopping_rule_check.tsv (dataset, setting, seed, value, metric) with
setting `k50` (all components) and `asym` (the asymptote k), ready for tuning_gain_check.py. Stdlib only.
"""
import csv
import pathlib

HERE = pathlib.Path(__file__).parent
ASYM_K = {"archr_High": "12", "archr_Low": "11", "brain10k": "9", "brain10k_peaks": "8", "shareseq_brain": "5", "shareseq_skin": "10"}

rows = []
with open(HERE / "spectral_auto_ncomps.tsv", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["metric"] != "leiden_ari" or r["dataset"] not in ASYM_K:
            continue
        setting = "k50" if r["k"] == "50" else "asym" if r["k"] == ASYM_K[r["dataset"]] else None
        if setting:
            rows.append((r["dataset"], setting, r["seed"], r["value"], "leiden_ari"))
with open(HERE / "tuning_stopping_rule_check.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["dataset", "setting", "seed", "value", "metric"])
    w.writerows(sorted(rows))
