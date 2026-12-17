"""Fast synthetic test for cellQC-rna and cellRNA: mito QC flags, the --qc hand-off and PCA shape.

Writes a 50-cell x 300-gene 10x-style h5 in the test. 5 genes are MT-; 3 cells
have >20% mito counts and must fail QC. All cells express >= 200 genes so only
the mito filter removes cells.
"""
import json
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
    _write_matrix(path, counts, genes)


def _write_matrix(path, counts, genes):
    """10x-style h5 from a dense cells x genes count matrix."""
    n_cells, n_genes = counts.shape
    data_csc = counts.T  # genes x cells, 10x layout
    rows, cols = np.nonzero(data_csc)
    order = np.lexsort((rows, cols))
    rows, cols = rows[order], cols[order]
    vals = data_csc[rows, cols]
    indptr = np.zeros(n_cells + 1, dtype=np.int64)
    np.add.at(indptr, cols + 1, 1)
    indptr = np.cumsum(indptr)
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("data", data=vals.astype(np.int32))
        g.create_dataset("indices", data=rows.astype(np.int64))
        g.create_dataset("indptr", data=indptr)
        g.create_dataset("shape", data=np.array([n_genes, n_cells], dtype=np.int32))
        g.create_dataset("barcodes", data=np.array([f"CELL{c:03d}-1".encode() for c in range(n_cells)]))
        feat = g.create_group("features")
        feat.create_dataset("id", data=np.array([f"ENSG{i:05d}".encode() for i in range(n_genes)]))
        feat.create_dataset("name", data=np.array([s.encode() for s in genes]))
        feat.create_dataset("feature_type", data=np.array([b"Gene Expression"] * n_genes))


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
    failed = {bc for bc, row in qc.items() if row[-1] == "false"}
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
    assert list(s.obs.columns) == ["total_counts", "n_genes_by_counts", "pct_counts_mt", "complexity", "pass_qc"]
    with np.errstate(divide="ignore", invalid="ignore"):
        want = np.log10(s.obs["n_genes_by_counts"].to_numpy()) / np.log10(s.obs["total_counts"].to_numpy())
    np.testing.assert_allclose(s.obs["complexity"].to_numpy(), want)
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


# ---- the optional gates (--max-genes, --min-counts, --max-counts, --min-complexity, --min-pct-mt) ----

GATE_CELLS = 40


def _gate_h5(path):
    """Cell c expresses 20 + c genes with 5 UMIs each, plus c mito UMIs: genes, counts and pct_mt all grow with c
    (except cell 0, tiny, and the last cell, huge)."""
    counts = np.zeros((GATE_CELLS, 120), dtype=np.int64)
    for c in range(GATE_CELLS):
        counts[c, 2:2 + 20 + c] = 5
        counts[c, 0] = c
    counts[0, 2:22] = 0  # one tiny cell and one huge one, so the MAD rule has outliers to cut
    counts[0, 2:5] = 2
    counts[-1, 2:] = 50
    _write_matrix(path, counts, ["MT-A", "MT-B"] + [f"G{i}" for i in range(118)])


def _gate_run(tmp_path, *flags):
    h5 = tmp_path / "gates.h5"
    if not h5.exists():
        _gate_h5(h5)
    r = run_qc(h5, tmp_path / "g.zarr", "--min-genes", "0", "--max-pct-mt", "100", "--table", str(tmp_path / "g.tsv"), *flags)
    assert r.returncode == 0, r.stderr
    rows = [line.split("\t") for line in (tmp_path / "g.tsv").read_text().splitlines()]
    cols = {name: np.array([row[i] for row in rows[1:]]) for i, name in enumerate(rows[0])}
    metrics = {k: cols[k].astype(float) for k in ("total_counts", "n_genes_by_counts", "pct_counts_mt", "complexity")}
    dec = json.loads((tmp_path / "g.cellQC-rna.decisions.json").read_text())
    return metrics, cols["pass_qc"] == "true", dec


@pytest.mark.parametrize(
    ("flags", "rule", "field"),
    [
        (("--max-genes", "40"), lambda m: m["n_genes_by_counts"] <= 40, "max_genes"),
        (("--min-counts", "300"), lambda m: m["total_counts"] >= 300, "min_counts"),
        (("--max-counts", "300"), lambda m: m["total_counts"] <= 300, "max_counts"),
        (("--min-complexity", "0.7"), lambda m: m["complexity"] >= 0.7, "min_complexity"),
        (("--min-pct-mt", "5"), lambda m: m["pct_counts_mt"] >= 5, "min_pct_mt"),
    ],
)
def test_each_new_gate(tmp_path, flags, rule, field):
    metrics, passed, dec = _gate_run(tmp_path, *flags)
    expect = rule(metrics)
    assert 0 < expect.sum() < GATE_CELLS  # the threshold really splits the cells
    assert (passed == expect).all()
    assert dec["counts"]["failed_by"][field] == int((~expect).sum())
    assert dec["diagnostics"]["thresholds"][field] == float(flags[1])
    assert dec["resolved"] == {}  # numeric: nothing was auto
    s = anndata.read_zarr(tmp_path / "g.zarr")
    assert s.uns[f"qc_{field}"] == float(flags[1])
    assert s.obs["pass_qc"].to_numpy().tolist() == expect.tolist()


def test_new_gates_are_off_unless_given(tmp_path):
    _, passed, dec = _gate_run(tmp_path)
    assert passed.all()
    assert set(dec["counts"]["failed_by"]) == {"min_genes", "max_pct_mt"}
    thr = dec["diagnostics"]["thresholds"]
    assert all(thr[k] is None for k in ("max_genes", "min_counts", "max_counts", "min_complexity", "min_pct_mt"))
    s = anndata.read_zarr(tmp_path / "g.zarr")
    assert not [k for k in s.uns if k.startswith("qc_") and k not in ("qc_min_genes", "qc_max_pct_mt", "qc_mt_prefix")]


def _mad_bound(x, sign):
    v = np.log1p(x)
    med = np.median(v)
    return np.expm1(med + sign * 3 * 1.4826 * np.median(np.abs(v - med)))


def test_auto_gates_follow_the_mad_rule(tmp_path):
    metrics, passed, dec = _gate_run(tmp_path, "--max-genes", "auto", "--min-counts", "auto", "--max-counts", "auto")
    for field, col, sign in [("max_genes", "n_genes_by_counts", 1), ("min_counts", "total_counts", -1), ("max_counts", "total_counts", 1)]:
        want = _mad_bound(metrics[col], sign)
        assert dec["resolved"][field] == pytest.approx(max(want, 0.0), rel=1e-9)
        assert "MAD" in dec["rules"][field]
        assert dec["diagnostics"]["thresholds"][field] == dec["resolved"][field]
    n, t = metrics["n_genes_by_counts"], metrics["total_counts"]
    expect = ((n <= dec["resolved"]["max_genes"] + 1e-6) & (t >= dec["resolved"]["min_counts"] - 1e-6)
              & (t <= dec["resolved"]["max_counts"] + 1e-6))
    assert (passed == expect).all()
    assert 0 < passed.sum() < GATE_CELLS
    again = run_qc(tmp_path / "gates.h5", tmp_path / "again.zarr", "--max-genes", "auto")
    assert "auto max_genes" in again.stderr  # printed, like auto min_genes


def test_droplet_min_counts_cuts_at_the_barcode_rank_knee(tmp_path):
    """300 cells with 1500 UMIs among 4000 empty droplets with 1-3 UMIs: the knee falls between the two groups."""
    counts = np.zeros((4300, 400), dtype=np.int64)
    counts[:300, 2:302] = 5
    for d in range(300, 4300):
        counts[d, 2 + d % 50] = 1 + d % 3
    h5 = tmp_path / "raw.h5"
    _write_matrix(h5, counts, ["MT-A", "MT-B"] + [f"G{i}" for i in range(398)])
    r = run_qc(h5, tmp_path / "d.zarr", "--min-genes", "0", "--min-counts", "droplet", "--table", str(tmp_path / "d.tsv"))
    assert r.returncode == 0, r.stderr
    assert "droplet min_counts" in r.stderr
    dec = json.loads((tmp_path / "d.cellQC-rna.decisions.json").read_text())
    assert 3 < dec["resolved"]["min_counts"] <= 1500
    assert "knee" in dec["rules"]["min_counts"]
    passed = [line.split("\t")[-1] for line in (tmp_path / "d.tsv").read_text().splitlines()[1:]]
    assert passed.count("true") == 300
    assert run_qc(h5, tmp_path / "x.zarr", "--max-counts", "droplet").returncode != 0


def test_invalid_new_gate_values_are_rejected(tmp_path):
    h5 = tmp_path / "gates.h5"
    _gate_h5(h5)
    r = run_qc(h5, tmp_path / "x.zarr", "--max-genes", "bogus")
    assert r.returncode == 1 and "invalid --max-genes" in r.stderr
    r = run_qc(h5, tmp_path / "x.zarr", "--min-complexity", "auto")
    assert r.returncode != 0  # numeric only


def test_decisions_json_has_the_contract_keys(tmp_path):
    """Sidecar beside the store; the contract's keys, the auto ones in resolved, a warning for a prefix that matches nothing."""
    rng = np.random.default_rng(0)
    h5 = tmp_path / "toy.h5"
    _write_h5(h5, rng)
    r = run_qc(h5, tmp_path / "01_qc.zarr", "--min-genes", "auto", "--mt-prefix", "mt-")
    assert r.returncode == 0, r.stderr
    side = tmp_path / "01_qc.cellQC-rna.decisions.json"
    d = json.loads(side.read_text())
    assert {"schema", "tool", "version", "phase", "resolved", "rules", "counts", "warnings", "diagnostics"} <= set(d)
    assert (d["schema"], d["tool"], d["phase"]) == (1, "cellQC-rna", "qc")
    assert list(d["resolved"]) == ["min_genes"] and isinstance(d["resolved"]["min_genes"], float)
    assert list(d["rules"]) == ["min_genes"]
    assert d["counts"]["cells_in"] == N_CELLS
    assert d["counts"]["cells_pass"] == N_CELLS - d["counts"]["failed_by"]["min_genes"]  # no mito gene: pct_mt is 0
    assert set(d["counts"]["failed_by"]) == {"min_genes", "max_pct_mt"}
    assert d["counts"]["failed_by"]["max_pct_mt"] == 0
    assert d["resolved"]["min_genes"] == d["diagnostics"]["thresholds"]["min_genes"]
    assert d["warnings"] and d["warnings"][0].startswith("no gene matches --mt-prefix 'mt-'")
    assert d["diagnostics"]["mt_genes"] == 0
    assert set(d["diagnostics"]["thresholds"]) == {"min_genes", "max_genes", "min_counts", "max_counts", "min_complexity", "min_pct_mt", "max_pct_mt"}

    r = run_qc(h5, tmp_path / "02_qc.zarr")
    d = json.loads((tmp_path / "02_qc.cellQC-rna.decisions.json").read_text())
    assert d["resolved"] == {} and d["warnings"] == [] and d["diagnostics"]["mt_genes"] == N_MT
    assert d["counts"]["failed_by"] == {"min_genes": 0, "max_pct_mt": len(HIGH_MITO)}
    assert d["diagnostics"]["thresholds"]["min_genes"] == 200.0
