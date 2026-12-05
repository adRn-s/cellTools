"""scRNA --hvg-* flags on a synthetic h5: two cell groups differing in 25 planted genes.

Every HVG method must pick the planted genes; presets are bundles of method + parameters;
the default run (no --hvg-* flag) keeps the old columns and writes no uns/hvg.
"""
import subprocess

import h5py
import numpy as np
import pytest

from cellTools.scrna import _find
from rna_qc import run_qc

anndata = pytest.importorskip("anndata")

N_CELLS, N_GENES, N_PLANTED = 300, 600, 25


def _write_h5(path):
    rng = np.random.default_rng(1)
    depth = rng.lognormal(0, 0.2, N_CELLS)
    mu = rng.lognormal(-0.3, 0.9, N_GENES)
    lam = np.outer(depth, mu)
    group = np.arange(N_CELLS) % 2
    # planted means spread over a range so the mean-variance trend is still set by the bulk
    hi = np.geomspace(3.0, 9.0, N_PLANTED)
    lam[np.ix_(group == 0, np.arange(N_PLANTED))] = hi
    lam[np.ix_(group == 1, np.arange(N_PLANTED))] = 0.1 * hi
    counts = rng.poisson(lam)
    data_csc = counts.T
    rows, cols = np.nonzero(data_csc)
    order = np.lexsort((rows, cols))
    rows, cols = rows[order], cols[order]
    indptr = np.zeros(N_CELLS + 1, dtype=np.int64)
    np.add.at(indptr, cols + 1, 1)
    indptr = np.cumsum(indptr)
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("data", data=data_csc[rows, cols].astype(np.int32))
        g.create_dataset("indices", data=rows.astype(np.int64))
        g.create_dataset("indptr", data=indptr)
        g.create_dataset("shape", data=np.array([N_GENES, N_CELLS], dtype=np.int32))
        g.create_dataset("barcodes", data=np.array([f"CELL{c:03d}-1".encode() for c in range(N_CELLS)]))
        feat = g.create_group("features")
        feat.create_dataset("id", data=np.array([f"ENSG{i:05d}".encode() for i in range(N_GENES)]))
        feat.create_dataset("name", data=np.array([f"G{i}".encode() for i in range(N_GENES)]))
        feat.create_dataset("feature_type", data=np.array([b"Gene Expression"] * N_GENES))


@pytest.fixture(scope="module")
def h5(tmp_path_factory):
    p = tmp_path_factory.mktemp("hvg") / "toy.h5"
    _write_h5(p)
    return p


def _run(h5, out, *extra, check=True):
    qc = out.with_suffix(".qc.tsv")
    q = run_qc(h5, qc, "--min-genes", "1", "--max-pct-mt", "100")
    assert q.returncode == 0, q.stderr
    r = subprocess.run(
        [_find(), "-i", str(h5), "-o", str(out), "--qc", str(qc), "--n-pcs", "10", "--n-hvg", "40",
         "-p", "2", *extra],
        check=False, capture_output=True, text=True,
    )
    if check:
        assert r.returncode == 0, r.stderr
    return r


def _planted_found(ad):
    # scDoublet-rna reads this column: it must stay boolean for every method
    assert ad.var["highly_variable"].dtype == bool
    hv = ad.var["highly_variable"].values
    names = ad.var_names[hv]
    return sum(f"G{i}" in set(names) for i in range(N_PLANTED))


def test_default_keeps_old_columns_and_writes_no_hvg_uns(h5, tmp_path):
    _run(h5, tmp_path / "d.zarr")
    ad = anndata.read_zarr(tmp_path / "d.zarr")
    assert list(ad.var.columns) == ["gene_ids", "highly_variable", "means", "variances", "variances_norm", "highly_variable_rank"]
    assert "hvg" not in ad.uns
    assert ad.var["highly_variable"].sum() == 40
    assert _planted_found(ad) >= 15


@pytest.mark.parametrize(
    "extra,column,method",
    [
        (["--hvg-preset", "seurat_v3"], "variances_norm", "loess_variance"),
        (["--hvg-method", "loess_variance", "--hvg-span", "0.5"], "variances_norm", "loess_variance"),
        (["--hvg-preset", "seurat"], "dispersions_norm", "binned_dispersion"),
        (["--hvg-preset", "cell_ranger"], "dispersions_norm", "binned_dispersion"),
        (["--hvg-method", "binned_dispersion", "--hvg-binning", "quantile", "--hvg-n-bins", "10"], "dispersions_norm", "binned_dispersion"),
        (["--hvg-preset", "pearson_residuals"], "residual_variances", "pearson_residuals"),
        (["--hvg-method", "pearson_residuals", "--hvg-theta", "10"], "residual_variances", "pearson_residuals"),
    ],
)
def test_each_method_selects_planted_genes_and_records_params(h5, tmp_path, extra, column, method):
    _run(h5, tmp_path / "m.zarr", *extra)
    ad = anndata.read_zarr(tmp_path / "m.zarr")
    assert column in ad.var.columns
    assert "highly_variable_rank" in ad.var.columns
    assert ad.var["highly_variable"].sum() == 40
    assert _planted_found(ad) >= 15, _planted_found(ad)
    assert str(ad.uns["hvg"]["method"]) == method
    assert ad.obsm["X_pca"].shape[1] == 10


def test_explicit_seurat_v3_preset_matches_default(h5, tmp_path):
    _run(h5, tmp_path / "d.zarr")
    _run(h5, tmp_path / "p.zarr", "--hvg-preset", "seurat_v3")
    a = anndata.read_zarr(tmp_path / "d.zarr")
    b = anndata.read_zarr(tmp_path / "p.zarr")
    assert (a.var["highly_variable"].values == b.var["highly_variable"].values).all()
    np.testing.assert_array_equal(a.obsm["X_pca"], b.obsm["X_pca"])


def test_cutoff_mode_ignores_n_hvg_and_is_recorded(h5, tmp_path):
    _run(h5, tmp_path / "c.zarr", "--hvg-preset", "seurat", "--hvg-min-disp", "1.0")
    ad = anndata.read_zarr(tmp_path / "c.zarr")
    n = int(ad.var["highly_variable"].sum())
    assert n != 40 and n >= 11  # PCA needs n_pcs (10) < n_hvg
    assert str(ad.uns["hvg"]["selection"]) == "cutoffs"
    assert float(ad.uns["hvg"]["min_disp"]) == 1.0
    ranks = ad.var["highly_variable_rank"].values
    assert np.isfinite(ranks).sum() == n


@pytest.mark.parametrize(
    "extra,msg",
    [
        (["--hvg-preset", "seurat", "--hvg-method", "loess_variance"], "conflicts"),
        (["--hvg-theta", "5"], "does not apply"),
        (["--hvg-preset", "seurat", "--hvg-span", "0.4"], "does not apply"),
        (["--hvg-method", "pearson_residuals", "--hvg-n-bins", "5"], "does not apply"),
        (["--hvg-span", "0"], "(0, 1]"),
    ],
)
def test_bad_hvg_flag_combinations_are_rejected(h5, tmp_path, extra, msg):
    r = _run(h5, tmp_path / "x.zarr", *extra, check=False)
    assert r.returncode != 0
    assert msg in r.stderr


def _batch_file(path, n_batches=2, header=True, drop=None):
    lines = ["barcode\tbatch"] if header else []
    for c in range(N_CELLS):
        if c == drop:
            continue
        lines.append(f"CELL{c:03d}-1\tB{c * n_batches // N_CELLS}")
    path.write_text("\n".join(lines) + "\n")


@pytest.mark.parametrize("extra", [[], ["--hvg-preset", "cell_ranger"], ["--hvg-preset", "pearson_residuals"]])
def test_batched_selection_records_batches_and_finds_planted_genes(h5, tmp_path, extra):
    bf = tmp_path / "batches.tsv"
    _batch_file(bf)
    _run(h5, tmp_path / "b.zarr", "--hvg-batch-file", str(bf), *extra)
    ad = anndata.read_zarr(tmp_path / "b.zarr")
    assert set(ad.obs["hvg_batch"]) == {"B0", "B1"}
    assert int(ad.uns["hvg"]["n_batches"]) == 2
    nb = ad.var["highly_variable_nbatches"].values
    assert nb.max() == 2 and ad.var["highly_variable"].sum() == 40
    assert _planted_found(ad) >= 15
    # genes selected come first by number of batches that picked them
    assert nb[ad.var["highly_variable"].values].mean() > 1.0


def test_batch_file_errors(h5, tmp_path):
    bf = tmp_path / "missing.tsv"
    _batch_file(bf, drop=7)
    r = _run(h5, tmp_path / "x.zarr", "--hvg-batch-file", str(bf), check=False)
    assert r.returncode != 0 and "no batch label" in r.stderr
    ok = tmp_path / "ok.tsv"
    _batch_file(ok)
    r = _run(h5, tmp_path / "y.zarr", "--hvg-batch-file", str(ok), "--hvg-preset", "seurat", "--hvg-min-disp", "1", check=False)
    assert r.returncode != 0 and "cutoff" in r.stderr
    tiny = tmp_path / "tiny.tsv"
    _batch_file(tiny, n_batches=60)  # 5 cells per batch
    r = _run(h5, tmp_path / "z.zarr", "--hvg-batch-file", str(tiny), check=False)
    assert r.returncode != 0 and "need at least 10 for per-batch" in r.stderr


def test_pca_input_pearson_residuals_separates_groups_and_is_recorded(h5, tmp_path):
    _run(h5, tmp_path / "d.zarr")
    _run(h5, tmp_path / "p.zarr", "--pca-input", "pearson_residuals", "--pca-theta", "50")
    d = anndata.read_zarr(tmp_path / "d.zarr")
    p = anndata.read_zarr(tmp_path / "p.zarr")
    group = (np.arange(N_CELLS) % 2).astype(float)
    for ad in (d, p):
        pc1 = ad.obsm["X_pca"][:, 0]
        assert abs(np.corrcoef(pc1, group)[0, 1]) > 0.8
    assert not np.allclose(np.abs(d.obsm["X_pca"][:, :3]), np.abs(p.obsm["X_pca"][:, :3]))
    assert str(p.uns["pca_input"]) == "pearson_residuals" and float(p.uns["pca_theta"]) == 50.0
    assert "pca_input" not in d.uns
    # X and the HVG selection are unchanged
    assert (d.var["highly_variable"].values == p.var["highly_variable"].values).all()
    assert abs(d.X - p.X).sum() == 0


def test_hvg_max_genes_caps_cutoff_mode_and_needs_a_cutoff(h5, tmp_path):
    r = _run(h5, tmp_path / "c.zarr", "--hvg-preset", "seurat", "--hvg-min-disp", "0.2", "--hvg-max-genes", "30")
    assert "cutoff mode selected 30 HVGs" in r.stderr
    ad = anndata.read_zarr(tmp_path / "c.zarr")
    assert ad.var["highly_variable"].sum() == 30
    assert int(ad.uns["hvg"]["max_genes"]) == 30
    bad = _run(h5, tmp_path / "d.zarr", "--hvg-max-genes", "30", check=False)
    assert bad.returncode != 0 and "does not apply" in bad.stderr
    bad2 = _run(h5, tmp_path / "e.zarr", "--hvg-preset", "seurat", "--hvg-max-genes", "30", check=False)
    assert bad2.returncode != 0 and "caps the cutoff mode" in bad2.stderr
