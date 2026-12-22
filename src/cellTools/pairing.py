"""Pair the RNA and ATAC inputs of a multiome workflow that do not come from one 10x h5.

Run as ``python3 -m cellTools.pairing <command>``. The multiome workflow calls it before its first stages:

``whitelist``     barcodes of the RNA input (10x ``.h5``, ``.h5ad`` or ``.h5mu``); with ``--atac-store`` the barcodes both
                  modalities share. Writes them one per line in RNA order, prints the overlap and fails when the share
                  of the RNA barcodes that the ATAC store also holds is below ``--min-overlap``.
``split-h5mu``    writes ``rna.h5ad`` and ``atac.zarr`` from a ``cellMuData`` ``.h5mu``.
``import-store``  copies an ATAC Zarr store, keeping the rows of a barcode file in that order.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

H5MU_MODALITIES = ("rna", "atac")


def _h5_barcodes(path: str) -> list[str]:
    import h5py

    with h5py.File(path, "r") as f:
        if "matrix/barcodes" in f:  # 10x
            return [b.decode() for b in f["matrix/barcodes"][()]]
        group = f["obs"]
        return _index(group)


def _index(group) -> list[str]:
    """The row names of an AnnData ``obs`` group (h5py or zarr): the dataset its ``_index`` attribute names."""
    from anndata.io import read_elem

    return [str(i) for i in read_elem(group).index]


def barcodes(path: str, modality: str | None = None) -> list[str]:
    """The cell barcodes of an input: 10x ``.h5``, ``.h5ad``, ``.h5mu`` (``modality`` picks the modality) or an
    AnnData ``.zarr`` store."""
    p = Path(path)
    if not p.exists():
        raise SystemExit(f"{path}: no such file")
    if p.is_dir():
        import zarr

        return _index(zarr.open_group(str(p), mode="r")["obs"])
    if p.suffix == ".h5mu":
        import h5py

        with h5py.File(path, "r") as f:
            mods = list(f["mod"])
            if modality not in mods:
                raise SystemExit(f"{path}: modality {modality!r} not found; it holds {', '.join(mods)}")
            return _index(f[f"mod/{modality}/obs"])
    return _h5_barcodes(path)


def overlap(rna: list[str], atac: list[str]) -> dict:
    """How many barcodes the two modalities share. ``fraction`` is the share of the RNA barcodes found in the ATAC."""
    a = set(atac)
    both = sum(1 for b in rna if b in a)
    return {"rna_total": len(rna), "atac_total": len(atac), "both": both, "rna_only": len(rna) - both,
            "atac_only": len(a) - both, "fraction": both / len(rna) if rna else 0.0}


def whitelist(rna: str, out: str, atac_store: str | None = None, min_overlap: float = 0.5,
              rna_modality: str = "rna", atac_modality: str = "atac") -> dict:
    rna_bcs = barcodes(rna, rna_modality)
    summary = {"rna_total": len(rna_bcs)}
    keep = rna_bcs
    if atac_store:
        atac_bcs = barcodes(atac_store, atac_modality)
        summary = overlap(rna_bcs, atac_bcs)
        if summary["both"] == 0 or summary["fraction"] < min_overlap:
            raise SystemExit(
                f"barcode overlap {summary['both']} of {summary['rna_total']} RNA barcodes "
                f"({summary['fraction']:.1%}) is below --min-overlap {min_overlap:.1%}; "
                f"ATAC has {summary['atac_total']} barcodes. Are RNA and ATAC from the same sample and barcode "
                "format (a -1 suffix on one side only is the usual cause)?")
        shared = set(atac_bcs)
        keep = [b for b in rna_bcs if b in shared]
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text("".join(b + "\n" for b in keep))
    return summary


def split_h5mu(path: str, outdir: str) -> dict:
    import mudata

    out = Path(outdir)
    rna_out, store = out / "rna.h5ad", out / "atac.zarr"
    if rna_out.exists() and store.exists() and min(rna_out.stat().st_mtime, store.stat().st_mtime) >= Path(path).stat().st_mtime:
        return {"skipped": "already split"}  # the RNA and the ATAC phases both ask for the split
    mdata = mudata.read_h5mu(path)
    missing = [m for m in H5MU_MODALITIES if m not in mdata.mod]
    if missing:
        raise SystemExit(f"{path}: modalities {', '.join(missing)} missing; it holds {', '.join(mdata.mod)}")
    out.mkdir(parents=True, exist_ok=True)
    rna, atac = mdata.mod["rna"], mdata.mod["atac"]
    rna.write_h5ad(out / "rna.h5ad")
    shutil.rmtree(store, ignore_errors=True)
    atac.write_zarr(store)
    return overlap(list(rna.obs_names), list(atac.obs_names))


def import_store(store: str, barcodes_file: str, out: str) -> int:
    import anndata

    names = [line for line in Path(barcodes_file).read_text().splitlines() if line]
    adata = anndata.read_zarr(store)
    missing = [b for b in names if b not in adata.obs_names]
    if missing:
        raise SystemExit(f"{len(missing)} barcodes of {barcodes_file} are not in {store}, e.g. {missing[0]}")
    sub = adata[names].copy()
    shutil.rmtree(out, ignore_errors=True)
    sub.write_zarr(out)
    return sub.n_obs


def main(argv=None) -> None:
    p = argparse.ArgumentParser(prog="cellTools.pairing", description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    w = sub.add_parser("whitelist", help="barcodes of the RNA input, or those shared with an ATAC store")
    w.add_argument("--rna", required=True, help="10x .h5, .h5ad or .h5mu")
    w.add_argument("-o", "--output", required=True, help="barcode file, one per line")
    w.add_argument("--atac-store", help="ATAC Zarr: keep only the barcodes it holds and check the overlap")
    w.add_argument("--min-overlap", type=float, default=0.5,
                   help="fail when fewer than this share of the RNA barcodes is in the ATAC store")
    w.add_argument("--rna-modality", default="rna", help="modality of the RNA input when it is an .h5mu")
    w.add_argument("--atac-modality", default="atac", help="modality of the ATAC input when it is an .h5mu")
    s = sub.add_parser("split-h5mu", help="write rna.h5ad and atac.zarr from a cellMuData .h5mu")
    s.add_argument("--input", required=True)
    s.add_argument("--outdir", required=True)
    i = sub.add_parser("import-store", help="copy an ATAC Zarr keeping the rows of a barcode file, in its order")
    i.add_argument("--store", required=True)
    i.add_argument("--barcodes", required=True)
    i.add_argument("-o", "--output", required=True)
    a = p.parse_args(argv)
    if a.cmd == "whitelist":
        res = whitelist(a.rna, a.output, a.atac_store, a.min_overlap, a.rna_modality, a.atac_modality)
    elif a.cmd == "split-h5mu":
        res = split_h5mu(a.input, a.outdir)
    else:
        res = {"rows": import_store(a.store, a.barcodes, a.output)}
    print(json.dumps(res), file=sys.stderr)


if __name__ == "__main__":
    main()
