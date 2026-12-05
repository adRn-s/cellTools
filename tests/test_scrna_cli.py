"""Fast synthetic test for scQC-rna and scRNA: mito QC flags, the --qc hand-off and PCA shape.

Writes a 50-cell x 300-gene 10x-style h5 in the test. 5 genes are MT-; 3 cells
have >20% mito counts and must fail QC. All cells express >= 200 genes so only
the mito filter removes cells.
"""
import subprocess

import h5py
import numpy as np
import pytest

from cellTools.scrna import _find
from rna_qc import run_qc

anndata = pytest.importorskip("anndata")

N_CELLS, N_GENES, N_MT = 50, 300, 5
HIGH_MITO = {3, 17, 41}


def _write_h5(path, rng):
    counts = np.zeros((N_CELLS, N_GENES), dtype=np.int64)
    for c in range(N_CELLS):
        expressed = rng.choice(np.arange(N_MT, N_GENES), size=220, replace=False)
        counts[c, expressed] = rng.integers(1, 20, size=expressed.size)
        mt_target = 0.3 if c in HIGH_MITO else 0.02
        mt_total = int(counts[c, N_MT:].sum() * mt_target / (1 - mt_target))
        counts[c, :N_MT] = 0
        counts[c, rng.integers(0, N_MT)] += mt_total
    genes = [f"MT-G{i}" if i < N_MT else f"G{i}" for i in range(N_GENES)]
    data_csc = counts.T  # genes x cells, 10x layout
    rows, cols = np.nonzero(data_csc)
    order = np.lexsort((rows, cols))
    rows, cols = rows[order], cols[order]
    vals = data_csc[rows, cols]
    indptr = np.zeros(N_CELLS + 1, dtype=np.int64)
    np.add.at(indptr, cols + 1, 1)
    indptr = np.cumsum(indptr)
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("data", data=vals.astype(np.int32))
        g.create_dataset("indices", data=rows.astype(np.int64))
        g.create_dataset("indptr", data=indptr)
        g.create_dataset("shape", data=np.array([N_GENES, N_CELLS], dtype=np.int32))
        g.create_dataset("barcodes", data=np.array([f"CELL{c:03d}-1".encode() for c in range(N_CELLS)]))
        feat = g.create_group("features")
        feat.create_dataset("id", data=np.array([f"ENSG{i:05d}".encode() for i in range(N_GENES)]))
        feat.create_dataset("name", data=np.array([s.encode() for s in genes]))
        feat.create_dataset("feature_type", data=np.array([b"Gene Expression"] * N_GENES))


def test_scrna_flags_mito_cells_and_writes_pca(tmp_path):
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    out = tmp_path / "rna.zarr"
    q = run_qc(h5, tmp_path / "rna.qc.tsv", "--min-genes", "200")
    assert q.returncode == 0, q.stderr
    r = subprocess.run(
        [_find(), "-i", str(h5), "-o", str(out), "--qc", str(tmp_path / "rna.qc.tsv"),
         "--n-pcs", "10", "--n-hvg", "100", "-p", "2"],
        check=False, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr

    qc = {
        line.split("\t")[0]: line.rstrip("\n").split("\t")
        for line in (tmp_path / "rna.qc.tsv").read_text().splitlines()[1:]
    }
    assert len(qc) == N_CELLS
    failed = {bc for bc, row in qc.items() if row[4] == "false"}
    assert failed == {f"CELL{c:03d}-1" for c in HIGH_MITO}

    ad = anndata.read_zarr(out)
    assert ad.obsm["X_pca"].shape == (N_CELLS - len(HIGH_MITO), 10)
    assert not (tmp_path / "rna.qc.tsv").with_name("rna.zarr.qc.tsv").exists()  # scRNA writes no QC table itself


def test_scrna_auto_thresholds_flag_same_cells(tmp_path):
    """--min-genes auto must still drop the 3 high-mito cells (default --max-pct-mt 20)."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    out = tmp_path / "rna_auto.zarr"
    q = run_qc(h5, tmp_path / "rna_auto.qc.tsv", "--min-genes", "auto")
    assert q.returncode == 0, q.stderr
    assert "auto min_genes" in q.stderr
    r = subprocess.run(
        [_find(), "-i", str(h5), "-o", str(out), "--qc", str(tmp_path / "rna_auto.qc.tsv"),
         "--n-pcs", "10", "--n-hvg", "100", "-p", "2"],
        check=False, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr

    qc = {
        line.split("\t")[0]: line.rstrip("\n").split("\t")
        for line in (tmp_path / "rna_auto.qc.tsv").read_text().splitlines()[1:]
    }
    failed = {bc for bc, row in qc.items() if row[4] == "false"}
    assert failed == {f"CELL{c:03d}-1" for c in HIGH_MITO}

    ad = anndata.read_zarr(out)
    assert ad.n_obs == N_CELLS - len(HIGH_MITO)


def test_scrna_invalid_threshold_rejected(tmp_path):
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    r = run_qc(h5, tmp_path / "x.qc.tsv", "--min-genes", "bogus")
    assert r.returncode == 1
    assert "invalid --min-genes" in r.stderr


def test_scrna_requires_matching_qc_table(tmp_path):
    """scRNA refuses to run without --qc, and with a table that lacks barcodes of the h5."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    r = subprocess.run([_find(), "-i", str(h5), "-o", str(tmp_path / "x.zarr")], capture_output=True, text=True)
    assert r.returncode != 0
    assert "--qc" in r.stderr

    qc = tmp_path / "q.tsv"
    assert run_qc(h5, qc).returncode == 0
    lines = qc.read_text().splitlines()
    qc.write_text("\n".join(lines[:-1]) + "\n")  # drop the last barcode
    r = subprocess.run([_find(), "-i", str(h5), "-o", str(tmp_path / "x.zarr"), "--qc", str(qc)],
                       capture_output=True, text=True)
    assert r.returncode == 1
    assert "is not in the table" in r.stderr


def test_scrna_follows_edited_pass_qc(tmp_path):
    """The gate lives in the table: flipping one pass_qc to false drops exactly that cell."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    qc = tmp_path / "q.tsv"
    assert run_qc(h5, qc).returncode == 0
    rows = [line.split("\t") for line in qc.read_text().splitlines()]
    for row in rows[1:]:
        if row[0] == "CELL000-1":
            row[4] = "false"
    qc.write_text("\n".join("\t".join(r) for r in rows) + "\n")
    out = tmp_path / "rna.zarr"
    r = subprocess.run([_find(), "-i", str(h5), "-o", str(out), "--qc", str(qc), "--n-pcs", "10", "--n-hvg", "100"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    ad = anndata.read_zarr(out)
    assert "CELL000-1" not in set(ad.obs_names)
    assert ad.n_obs == N_CELLS - len(HIGH_MITO) - 1


def test_scrna_write_removed_stores_failed_cells(tmp_path):
    """--write-removed writes the 3 high-mito cells' raw counts; default writes no such file."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    assert run_qc(h5, tmp_path / "toy.qc.tsv").returncode == 0
    base = ["-i", str(h5), "--qc", str(tmp_path / "toy.qc.tsv"), "--n-pcs", "10", "--n-hvg", "100", "-p", "2"]
    r = subprocess.run([_find(), *base, "-o", str(tmp_path / "plain.zarr")], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert not (tmp_path / "plain.removed.zarr").exists()

    out = tmp_path / "rna.zarr"
    r = subprocess.run([_find(), *base, "-o", str(out), "--write-removed"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    kept = anndata.read_zarr(out)
    removed = anndata.read_zarr(tmp_path / "rna.removed.zarr")
    assert set(removed.obs_names) == {f"CELL{c:03d}-1" for c in HIGH_MITO}
    assert not set(removed.obs_names) & set(kept.obs_names)
    assert list(removed.var_names) == list(kept.var_names)
    assert not removed.obs["pass_qc"].any()
    assert (removed.obs["pct_counts_mt"] > 20).all()
    # raw counts: integers, row sums equal total_counts restricted to kept genes
    x = removed.layers["counts"].toarray()
    assert np.array_equal(x, np.round(x))
    assert (x.sum(axis=1) <= removed.obs["total_counts"].to_numpy() + 1e-6).all()
    assert (removed.X.toarray() == x).all()
