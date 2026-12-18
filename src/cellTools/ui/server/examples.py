"""Public example datasets from CELLxGENE that have RNA and ATAC: the catalog and the download.

``cxg_catalog.json`` is a snapshot (made by ``python -m cellTools.ui.server.examples --refresh``); the app
never queries the CELLxGENE API itself. A dataset is listed when the portal ships its fragments file
(``ATAC_FRAGMENT`` + ``ATAC_INDEX``) next to the h5ad. The h5ad holds the RNA counts only.
"""
from __future__ import annotations

import json
import os
import sys
import urllib.request
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

API = "https://api.cellxgene.cziscience.com/curation/v1"
CATALOG = Path(__file__).with_name("cxg_catalog.json")
ASSETS = ("H5AD", "ATAC_FRAGMENT", "ATAC_INDEX")
FILE_NAMES = {"H5AD": "rna.h5ad", "ATAC_FRAGMENT": "fragments.tsv.gz", "ATAC_INDEX": "fragments.tsv.gz.tbi"}
CHUNK = 1 << 20


def _get_json(url: str) -> object:
    with urllib.request.urlopen(url, timeout=60) as r:  # noqa: S310 (fixed https API)
        return json.load(r)


def _entry(collection: dict, dataset_id: str) -> dict | None:
    d = _get_json(f"{API}/collections/{collection['collection_id']}/datasets/{dataset_id}")
    assets = {a["filetype"]: a for a in d.get("assets") or []}
    if not all(k in assets for k in ASSETS) or not any("multiome" in a["label"] for a in d["assay"]):
        return None
    return dict(
        id=dataset_id, collection_id=collection["collection_id"], title=d["title"],
        collection=collection.get("name", ""), doi=collection.get("doi"),
        organism=[o["label"] for o in d["organism"]], tissue=sorted({t["label"] for t in d["tissue"]}),
        disease=sorted({t["label"] for t in d["disease"]}), assay=[a["label"] for a in d["assay"]],
        cell_count=d.get("cell_count"),
        files={k: dict(url=assets[k]["url"], bytes=assets[k]["filesize"]) for k in ASSETS})


def refresh(path: Path = CATALOG) -> int:
    """Rebuild the snapshot from the CELLxGENE curation API; returns the number of datasets."""
    todo = [(c, d["dataset_id"]) for c in _get_json(f"{API}/collections") for d in c["datasets"]
            if any("multiome" in a["label"] for a in d["assay"])]
    with ThreadPoolExecutor(8) as pool:
        found = [e for e in pool.map(lambda t: _entry(*t), todo) if e]
    found.sort(key=lambda e: e["files"]["ATAC_FRAGMENT"]["bytes"])
    path.write_text(json.dumps(dict(source=API, datasets=found), indent=1) + "\n")
    return len(found)


def catalog() -> list[dict]:
    return json.loads(CATALOG.read_text())["datasets"]


def find(dataset_id: str) -> dict | None:
    return next((e for e in catalog() if e["id"] == dataset_id), None)


def folder(outdir: str | Path, dataset_id: str) -> Path:
    return Path(outdir) / "examples" / dataset_id


def status(outdir: str | Path, entry: dict) -> dict[str, int]:
    """Bytes already downloaded per asset (complete files only count in full)."""
    d = folder(outdir, entry["id"])
    return {k: (d / FILE_NAMES[k]).stat().st_size if (d / FILE_NAMES[k]).is_file() else 0 for k in ASSETS}


def download(outdir: str | Path, entry: dict, progress: Callable[[int, int], None] = lambda done, total: None) -> Path:
    """Fetch the three files into ``<outdir>/examples/<id>/``. A finished file is kept; an unfinished one is
    resumed from its ``.part``. Returns the folder."""
    d = folder(outdir, entry["id"])
    d.mkdir(parents=True, exist_ok=True)
    total = sum(f["bytes"] for f in entry["files"].values())
    done = sum(s for s in status(outdir, entry).values())
    progress(done, total)
    for kind in ASSETS:
        target, info = d / FILE_NAMES[kind], entry["files"][kind]
        if target.is_file() and target.stat().st_size == info["bytes"]:
            continue
        part = target.with_name(target.name + ".part")
        have = part.stat().st_size if part.is_file() else 0
        done += have
        req = urllib.request.Request(info["url"], headers={"Range": f"bytes={have}-"} if have else {})
        with urllib.request.urlopen(req, timeout=60) as r, open(part, "ab" if have else "wb") as out:  # noqa: S310
            if have and r.status != 206:  # server ignored the range: start over
                out.truncate(0)
                done -= have
            while block := r.read(CHUNK):
                out.write(block)
                done += len(block)
                progress(done, total)
        if part.stat().st_size != info["bytes"]:
            raise OSError(f"{target.name}: got {part.stat().st_size} bytes, expected {info['bytes']}")
        os.replace(part, target)
    return d


if __name__ == "__main__":
    if sys.argv[1:] != ["--refresh"]:
        sys.exit("usage: python -m cellTools.ui.server.examples --refresh")
    print(f"{refresh()} datasets written to {CATALOG}", file=sys.stderr)
