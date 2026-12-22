"""cellWNN defaults match Seurat: per-cell L2 normalisation (off with --no-l2-norm) and Seurat kernels (muon kernels with --muon)."""
import shutil
import subprocess

import anndata as ad
import numpy as np
import pytest
import scipy.sparse as sp
import zarr


def _bin(name):
    exe = shutil.which(name)
    if exe is None:
        pytest.skip(f"{name} not on PATH (uv pip install -e . and cargo build --release)")
    return exe


def _store(path, key, emb):
    a = ad.AnnData(X=sp.csr_matrix((len(emb), 1), dtype=np.float32))
    a.obs_names = [f"c{i}" for i in range(len(emb))]
    a.obsm[key] = emb
    a.write_zarr(str(path))


def _wnn(tmp_path, name, rna, atac, *extra):
    d = tmp_path / name
    d.mkdir()
    _store(d / "m1.zarr", "X_pca", rna)
    _store(d / "m2.zarr", "X_spectral", atac)
    out = d / "wnn.zarr"
    r = subprocess.run(
        [_bin("cellWNN"), "--input1", str(d / "m1.zarr"), "--input2", str(d / "m2.zarr"),
         "-o", str(out), "--n-multineighbors", "100", *extra],
        check=True, capture_output=True, text=True,
    )
    g = ad.read_zarr(zarr.open_group(str(out), mode="r", use_consolidated=False))
    return g.obsp["wnn_connectivities"].tocsr(), r.stderr


def _data():
    rng = np.random.default_rng(3)
    grp = np.repeat([0, 1, 2], 150)
    centers = rng.normal(scale=3.0, size=(3, 10))
    rna = centers[grp] + rng.normal(size=(450, 10))
    atac = centers[grp][:, ::-1] + rng.normal(size=(450, 10))
    scale = rng.uniform(0.2, 5.0, size=(450, 1))  # per-cell depth-like constant
    return rna, atac, scale


def _edges(m):
    m = sp.csr_matrix(m)
    m.eliminate_zeros()
    return set(zip(*m.nonzero()))


def test_l2_norm_default_is_invariant_to_per_cell_scale(tmp_path):
    rna, atac, scale = _data()
    base, err = _wnn(tmp_path, "base", rna, atac)
    scaled, _ = _wnn(tmp_path, "scaled", rna * scale, atac)
    assert "l2_norm=on" in err
    assert _edges(base) == _edges(scaled)
    assert abs(base - scaled).max() < 1e-4


def test_no_l2_norm_is_sensitive_to_per_cell_scale(tmp_path):
    rna, atac, scale = _data()
    base, err = _wnn(tmp_path, "base", rna, atac, "--no-l2-norm")
    scaled, _ = _wnn(tmp_path, "scaled", rna * scale, atac, "--no-l2-norm")
    assert "l2_norm=off" in err
    assert _edges(base) != _edges(scaled)


def test_muon_flag_runs_and_stays_scale_invariant(tmp_path):
    rna, atac, scale = _data()
    base, _ = _wnn(tmp_path, "mbase", rna, atac, "--muon")
    scaled, _ = _wnn(tmp_path, "mscaled", rna * scale, atac, "--muon")
    assert base.nnz > 0
    assert _edges(base) == _edges(scaled)
