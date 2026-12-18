#!/usr/bin/env python
"""Apply rule 2 of tuning_stopping_rule.md to a long per-seed benchmark TSV.

For each dataset: mean and seed sd of the baseline and of the candidate setting. A dataset is a gain when
(candidate - baseline) > 2 sd, a loss when it is < -1 sd, else noise; sd = larger of the two seed sds. Overall PASS when at
least 2 datasets gain and none loses. Fewer than 3 seeds in either setting on a dataset makes it "no floor" (neither gain nor
loss) and the verdict cannot be PASS.

Usage: tuning_gain_check.py FILE.tsv --baseline B --candidate C [--dataset-col dataset] [--setting-col setting]
       [--seed-col seed] [--value-col value] [--where COL=VAL ...] [--lower-better]
--where filters rows, e.g. --where metric=ari_sc10k. Stdlib only.
"""
import argparse
import csv
import statistics as st
import sys


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("tsv")
    a.add_argument("--baseline", required=True)
    a.add_argument("--candidate", required=True)
    a.add_argument("--dataset-col", default="dataset")
    a.add_argument("--setting-col", default="setting")
    a.add_argument("--seed-col", default="seed")
    a.add_argument("--value-col", default="value")
    a.add_argument("--where", action="append", default=[], metavar="COL=VAL")
    a.add_argument("--lower-better", action="store_true")
    args = a.parse_args()
    where = [w.split("=", 1) for w in args.where]
    vals = {}  # (dataset, setting) -> {seed: value}
    with open(args.tsv, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if any(r[c] != v for c, v in where) or r[args.setting_col] not in (args.baseline, args.candidate):
                continue
            if r[args.value_col] == "":
                continue
            vals.setdefault((r[args.dataset_col], r[args.setting_col]), {})[r[args.seed_col]] = float(r[args.value_col])
    sign = -1 if args.lower_better else 1
    verdicts = []
    print(f"{'dataset':<20}{'n':>3}{'base':>10}{'cand':>10}{'diff':>10}{'sd':>9}  verdict")
    for ds in sorted({d for d, _ in vals}):
        b, c = vals.get((ds, args.baseline), {}), vals.get((ds, args.candidate), {})
        if len(b) < 3 or len(c) < 3:
            verdicts.append("nofloor")
            print(f"{ds:<20}{min(len(b), len(c)):>3}{'':>10}{'':>10}{'':>10}{'':>9}  no floor (<3 seeds)")
            continue
        sd = max(st.stdev(b.values()), st.stdev(c.values()))
        diff = sign * (st.mean(c.values()) - st.mean(b.values()))
        v = "gain" if diff > 2 * sd else "loss" if diff < -sd else "noise"
        verdicts.append(v)
        print(f"{ds:<20}{min(len(b), len(c)):>3}{st.mean(b.values()):>10.4f}{st.mean(c.values()):>10.4f}{diff:>+10.4f}{sd:>9.4f}  {v}")
    ok = verdicts.count("gain") >= 2 and "loss" not in verdicts and "nofloor" not in verdicts
    print("PASS" if ok else "FAIL (opt-in or archive, see tuning_stopping_rule.md rule 4)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
