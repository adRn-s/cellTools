"""Fast synthetic test for cellQC-rna and cellRNA: mito QC flags, the --qc hand-off and PCA shape.

Writes a 50-cell x 300-gene 10x-style h5 in the test. 5 genes are MT-; 3 cells
have >20% mito counts and must fail QC. All cells express >= 200 genes so only
the mito filter removes cells.
"""
import subprocess

import h5py
import numpy as np
import pytest
from rna_qc import run_qc

from cellTools.cellrna import _find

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


def test_cellrna_flags_mito_cells_and_writes_pca(tmp_path):
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    out = tmp_path / "rna.zarr"
    q = run_qc(h5, tmp_path / "rna.qc.zarr", "--min-genes", "200", "--table", str(tmp_path / "rna.qc.tsv"))
    assert q.returncode == 0, q.stderr
    r = subprocess.run(
        [_find(), "-i", str(tmp_path / "rna.qc.zarr"), "-o", str(out), "--n-pcs", "10", "--n-hvg", "100", "-p", "2"],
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
    assert not (tmp_path / "rna.zarr.qc.tsv").exists()  # cellRNA writes no QC table itself


def test_qc_store_bundles_counts_metrics_gate_and_thresholds(tmp_path):
    """The cellQC-rna store holds every cell: raw counts, the metrics, pass_qc and the thresholds (auto resolved)."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    q = run_qc(h5, tmp_path / "qc.zarr", "--min-genes", "auto", "--max-pct-mt", "25", "--mt-prefix", "MT-")
    assert q.returncode == 0, q.stderr
    s = anndata.read_zarr(tmp_path / "qc.zarr")
    assert s.shape == (N_CELLS, N_GENES)
    x = s.X.toarray()
    assert np.array_equal(x, np.round(x)) and (x >= 0).all()
    assert np.allclose(x.sum(axis=1), s.obs["total_counts"].to_numpy())
    assert list(s.obs.columns) == ["total_counts", "n_genes_by_counts", "pct_counts_mt", "pass_qc"]
    assert s.obs["pass_qc"].dtype == bool and s.obs["pass_qc"].sum() == N_CELLS - len(HIGH_MITO)
    assert list(s.var["gene_ids"])[:2] == ["ENSG00000", "ENSG00001"] and s.var_names[0] == "MT-G0"
    assert s.uns["qc_max_pct_mt"] == 25 and s.uns["qc_mt_prefix"] == "MT-"
    assert 200 < s.uns["qc_min_genes"] <= 222  # the number auto picked (zero MAD: the median, 221 genes), not a string


def test_cellrna_auto_thresholds_flag_same_cells(tmp_path):
    """--min-genes auto must still drop the 3 high-mito cells (default --max-pct-mt 20)."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    out = tmp_path / "rna_auto.zarr"
    q = run_qc(h5, tmp_path / "rna_auto.qc.zarr", "--min-genes", "auto")
    assert q.returncode == 0, q.stderr
    assert "auto min_genes" in q.stderr
    r = subprocess.run(
        [_find(), "-i", str(tmp_path / "rna_auto.qc.zarr"), "-o", str(out), "--n-pcs", "10", "--n-hvg", "100", "-p", "2"],
        check=False, capture_output=True, text=True,
    )
    assert r.returncode == 0, r.stderr

    gate = anndata.read_zarr(tmp_path / "rna_auto.qc.zarr").obs["pass_qc"]
    failed = set(gate.index[~gate.to_numpy()])
    assert failed == {f"CELL{c:03d}-1" for c in HIGH_MITO}

    ad = anndata.read_zarr(out)
    assert ad.n_obs == N_CELLS - len(HIGH_MITO)


def test_cellrna_invalid_threshold_rejected(tmp_path):
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    r = run_qc(h5, tmp_path / "x.qc.zarr", "--min-genes", "bogus")
    assert r.returncode == 1
    assert "invalid --min-genes" in r.stderr


def test_cellrna_h5_with_tsv_gives_the_same_result_as_the_store(tmp_path):
    """The optional path (10x h5 + cellQC-rna --table) must match the default one (the cellQC-rna store)."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    assert run_qc(h5, tmp_path / "qc.zarr", "--table", str(tmp_path / "qc.tsv")).returncode == 0
    common = ["--n-pcs", "10", "--n-hvg", "100", "-p", "2", "--seed", "0"]
    a = subprocess.run([_find(), "-i", str(tmp_path / "qc.zarr"), "-o", str(tmp_path / "a.zarr"), *common], capture_output=True, text=True, check=False)
    b = subprocess.run([_find(), "-i", str(h5), "--qc", str(tmp_path / "qc.tsv"), "-o", str(tmp_path / "b.zarr"), *common],
                       capture_output=True, text=True, check=False)
    assert a.returncode == 0 and b.returncode == 0, a.stderr + b.stderr
    za, zb = anndata.read_zarr(tmp_path / "a.zarr"), anndata.read_zarr(tmp_path / "b.zarr")
    assert list(za.obs_names) == list(zb.obs_names) and list(za.var_names) == list(zb.var_names)
    np.testing.assert_allclose(za.obsm["X_pca"], zb.obsm["X_pca"])
    assert (za.X != zb.X).nnz == 0


def test_cellrna_input_mistakes_are_refused(tmp_path):
    """An h5 needs --qc; a store must not get one; a store without pass_qc is not a cellQC-rna store; no overwriting the input."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    out = str(tmp_path / "x.zarr")
    r = subprocess.run([_find(), "-i", str(h5), "-o", out], capture_output=True, text=True, check=False)
    assert r.returncode == 1 and "needs --qc" in r.stderr

    store, tsv = tmp_path / "qc.zarr", tmp_path / "qc.tsv"
    assert run_qc(h5, store, "--table", str(tsv)).returncode == 0
    r = subprocess.run([_find(), "-i", str(store), "--qc", str(tsv), "-o", out], capture_output=True, text=True, check=False)
    assert r.returncode == 1 and "carries its own pass_qc" in r.stderr
    r = subprocess.run([_find(), "-i", str(store), "-o", str(store)], capture_output=True, text=True, check=False)
    assert r.returncode == 1 and "must differ" in r.stderr
    assert (store / "zarr.json").exists()  # the input survived

    s = anndata.read_zarr(store)
    del s.obs["pass_qc"]
    s.write_zarr(tmp_path / "nogate.zarr")
    r = subprocess.run([_find(), "-i", str(tmp_path / "nogate.zarr"), "-o", out], capture_output=True, text=True, check=False)
    assert r.returncode == 1 and "not a cellQC-rna store" in r.stderr


def test_cellrna_tsv_must_cover_every_barcode(tmp_path):
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    tsv = tmp_path / "q.tsv"
    assert run_qc(h5, tmp_path / "qc.zarr", "--table", str(tsv)).returncode == 0
    lines = tsv.read_text().splitlines()
    tsv.write_text("\n".join(lines[:-1]) + "\n")  # drop the last barcode
    r = subprocess.run([_find(), "-i", str(h5), "-o", str(tmp_path / "x.zarr"), "--qc", str(tsv)], capture_output=True, text=True, check=False)
    assert r.returncode == 1
    assert "is not in the table" in r.stderr


def test_cellrna_follows_edited_pass_qc(tmp_path):
    """The gate lives in the store: flipping one pass_qc to false drops exactly that cell."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    store = tmp_path / "qc.zarr"
    assert run_qc(h5, store).returncode == 0
    s = anndata.read_zarr(store)
    s.obs.loc["CELL000-1", "pass_qc"] = False
    s.write_zarr(tmp_path / "edited.zarr")
    out = tmp_path / "rna.zarr"
    r = subprocess.run([_find(), "-i", str(tmp_path / "edited.zarr"), "-o", str(out), "--n-pcs", "10", "--n-hvg", "100"],
                       capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
    ad = anndata.read_zarr(out)
    assert "CELL000-1" not in set(ad.obs_names)
    assert ad.n_obs == N_CELLS - len(HIGH_MITO) - 1


def test_cellrna_write_removed_stores_failed_cells(tmp_path):
    """--write-removed writes the 3 high-mito cells' raw counts; default writes no such file."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    assert run_qc(h5, tmp_path / "toy.qc.zarr").returncode == 0
    base = ["-i", str(tmp_path / "toy.qc.zarr"), "--n-pcs", "10", "--n-hvg", "100", "-p", "2"]
    r = subprocess.run([_find(), *base, "-o", str(tmp_path / "plain.zarr")], capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
    assert not (tmp_path / "plain.removed.zarr").exists()

    out = tmp_path / "rna.zarr"
    r = subprocess.run([_find(), *base, "-o", str(out), "--write-removed"], capture_output=True, text=True, check=False)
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
