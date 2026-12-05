"""Whole-genome brain10k benchmark: cellTools vs SnapATAC2. Writes results.csv and qc_compare.csv.

Run from the repo root with .venv/bin on PATH:  python data/brain10k_work/bench.py [threads]
"""
import csv
import json
import subprocess
import sys
from pathlib import Path

import anndata
import numpy as np
import pandas as pd

W = Path("data/brain10k_work")  # scratch dir: wg_cells.fragments.tsv.gz + cells.txt (see docs)
B = Path("data/brain10k/10k_Human_Brain_MO_gemx_")
FRAG = W / "wg_cells.fragments.tsv.gz"
SIZES = Path("data/reference/GRCh38.chrom.sizes")
GTF = "data/reference/gencode.v44.annotation.gtf.gz"
PEAKS = f"{B}atac_peaks.bed"
T = sys.argv[1] if len(sys.argv) > 1 else "16"
rows = []


def run(tool, step, cmd):
    """Run cmd under /usr/bin/time; record wall seconds and peak RSS (GB)."""
    t = W / "time.txt"
    subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(t)] + cmd, check=True)
    wall, rss = t.read_text().split()[-2:]
    rows.append((tool, step, float(wall), int(rss) / 1e6, T))
    print(rows[-1], flush=True)


tiles = W / "wg_tiles.zarr"
subprocess.run(["rm", "-rf", str(tiles)], check=True)
run("cellTools", "tile_matrix_5kb", ["cellCountMatrix-atac", "-i", str(FRAG), "-o", str(tiles), "--chrom-sizes", str(SIZES),
                                      "--bins", "5000", "-p", T, "--barcodes", str(W / "cells.txt")])
run("cellTools", "qc_frip_tss", ["cellQC-atac", "-i", str(tiles), "-f", str(FRAG), "-p", PEAKS, "-t", GTF, "-n", T,
                                  "--min-fragments", "0", "--min-tsse", "0"])

# SnapATAC2 in a child process so its peak RSS is measured separately
snap = f"""
import json, time, snapatac2 as snap, pandas as pd
snap.set_log_level("ERROR") if hasattr(snap, "set_log_level") else None
sizes = {{l.split()[0]: int(l.split()[1]) for l in open("{SIZES}")}}
t = time.time(); a = snap.pp.import_fragments("{FRAG}", chrom_sizes=sizes, file=None, sorted_by_barcode=False, min_num_fragments=1, n_jobs={T}); t1 = time.time() - t
t = time.time(); snap.metrics.frip(a, {{"f": "{PEAKS}"}}, count_as_insertion=True, n_jobs={T}); t2 = time.time() - t
t = time.time(); snap.metrics.tsse(a, "{GTF}", n_jobs={T}); t3 = time.time() - t
a.obs[["f", "tsse"]].rename(columns={{"f": "FRiP", "tsse": "TSS_enrichment"}}).to_csv("{W}/snap_qc.csv")
print(json.dumps([t1, t2, t3]))
""".strip()
(W / "snap_run.py").write_text(snap)
tf = W / "time.txt"
out = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tf), sys.executable, str(W / "snap_run.py")],
                     check=True, capture_output=True, text=True).stdout.strip().splitlines()[-1]
t1, t2, t3 = json.loads(out)
rss = int(tf.read_text().split()[-1]) / 1e6
rows += [("snapatac2", "import_fragments", t1, rss, T), ("snapatac2", "frip", t2, rss, T), ("snapatac2", "tsse", t3, rss, T)]

with open(W / "results.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["tool", "step", "wall_s", "peak_rss_gb", "threads"])
    w.writerows(rows)

# per-cell agreement
mine = anndata.read_zarr(tiles).obs
ref = pd.read_csv(W / "snap_qc.csv", index_col=0).reindex(mine.index)
cmp = []
for c in ["FRiP", "TSS_enrichment"]:
    cmp.append((c, len(mine), float(np.corrcoef(mine[c], ref[c])[0, 1]), float(np.median(mine[c] / np.maximum(ref[c], 1e-9)))))
pd.DataFrame(cmp, columns=["metric", "n_cells", "pearson", "median_ratio"]).to_csv(W / "qc_compare.csv", index=False)
print(pd.read_csv(W / "results.csv"))
print(pd.read_csv(W / "qc_compare.csv"))
