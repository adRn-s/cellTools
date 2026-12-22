"""cellStability: SplitMix64 seed derivation, ARI on synthetic labels, CLI args and env defaults."""
import numpy as np
import pytest

from cellTools.cellstability import ari_pairs, derive_seeds, mix, parse_args

# values of the Rust mix() in SEED CONTRACT (b) for (seed, i)
PINNED = {(0, 0): 16294208416658607535, (0, 1): 7960286522194355700, (1, 0): 10451216379200822465}


@pytest.mark.parametrize(("seed", "i"), list(PINNED))
def test_mix_matches_contract(seed, i):
    assert mix(seed, i) == PINNED[(seed, i)]


def test_derive_seeds_uses_mix_and_skips_master():
    seeds = derive_seeds(0, 3)
    assert seeds == [mix(0, 0), mix(0, 1), mix(0, 2)]
    assert 0 not in seeds and len(set(seeds)) == 3


def test_ari_identical_and_permuted_labels_is_one():
    pytest.importorskip("sklearn.metrics")
    a = np.array([0, 0, 1, 1, 2, 2])
    pairs = ari_pairs([a, np.array([5, 5, 7, 7, 9, 9]), a])
    assert pairs == pytest.approx([1.0, 1.0, 1.0])


def test_ari_orthogonal_split_is_minus_half():
    pytest.importorskip("sklearn.metrics")
    # 2x2 contingency with all cells in one bin each: ARI = (0 - 2/3) / (2 - 2/3) = -0.5
    assert ari_pairs([np.array([0, 0, 1, 1]), np.array([0, 1, 0, 1])]) == pytest.approx([-0.5])


def test_env_defaults(monkeypatch):
    monkeypatch.delenv("CELLTOOLS_SEED", raising=False)
    monkeypatch.delenv("CELLTOOLS_SEED_SWEEPS", raising=False)
    a = parse_args(["-i", "s.zarr", "--stage", "cluster"])
    assert (a.seed, a.seeds) == (0, 5)


def test_env_sets_defaults_and_explicit_flags_win(monkeypatch):
    monkeypatch.setenv("CELLTOOLS_SEED", "7")
    monkeypatch.setenv("CELLTOOLS_SEED_SWEEPS", "4")
    a = parse_args(["-i", "s.zarr", "--stage", "spectral"])
    assert (a.seed, a.seeds) == (7, 4)
    b = parse_args(["-i", "s.zarr", "--stage", "spectral", "--seed", "3", "--seeds", "2"])
    assert (b.seed, b.seeds) == (3, 2)


@pytest.mark.parametrize("argv", [["--seeds", "1"], ["--seed", str(2**64)]])
def test_rejects_bad_counts_and_seeds(argv):
    with pytest.raises(SystemExit):
        parse_args(["-i", "s.zarr", "--stage", "cluster", *argv])


def test_rejects_non_integer_env(monkeypatch):
    monkeypatch.setenv("CELLTOOLS_SEED_SWEEPS", "five")
    with pytest.raises(SystemExit):
        parse_args(["-i", "s.zarr", "--stage", "cluster"])


def test_random_seed_from_flag_and_env(monkeypatch, capsys):
    a = parse_args(["-i", "s.zarr", "--stage", "cluster", "--seed", "random"])
    assert 0 <= a.seed < 2**64
    assert f"master seed = {a.seed} (random" in capsys.readouterr().err
    monkeypatch.setenv("CELLTOOLS_SEED", "random")
    b = parse_args(["-i", "s.zarr", "--stage", "cluster"])
    assert 0 <= b.seed < 2**64
    c = parse_args(["-i", "s.zarr", "--stage", "cluster", "--seed", "3"])
    assert c.seed == 3


def test_rejects_bad_seed_env(monkeypatch):
    monkeypatch.setenv("CELLTOOLS_SEED", "abc")
    with pytest.raises(SystemExit):
        parse_args(["-i", "s.zarr", "--stage", "cluster"])


def test_cluster_stage_works_on_a_copy(tmp_path, monkeypatch):
    pytest.importorskip("sklearn.metrics")
    ad = pytest.importorskip("anndata")
    from cellTools import cellstability as cs

    store = tmp_path / "in.zarr"
    ad.AnnData(np.zeros((6, 2), dtype=np.float32)).write_zarr(store)

    def fake_run(tool, args):  # stands in for cellCluster-rs: writes the --key-added labels into the -i store
        work, key = args[1], args[args.index("--key-added") + 1]
        a = ad.read_zarr(work)
        a.obs[key] = ["a", "a", "b", "b", "c", "c"]
        a.write_zarr(work)

    monkeypatch.setattr(cs, "_run", fake_run)
    counts, pairs = cs._cluster_stage(store, [1, 2], "g", 1, tmp_path / "wd")
    assert counts == [3, 3] and pairs == pytest.approx([1.0])
    assert not [c for c in ad.read_zarr(store).obs.columns if c.startswith("stability_")]
    assert (tmp_path / "wd" / "cluster.zarr").is_dir()
