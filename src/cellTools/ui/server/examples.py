"""Public example datasets from CELLxGENE that have RNA and ATAC: the catalog and the download.

``cxg_catalog.json`` is a snapshot (made by ``python -m cellTools.ui.server.examples --refresh``); the app
never queries the CELLxGENE API itself. A dataset is listed when the portal ships its fragments file
(``ATAC_FRAGMENT`` + ``ATAC_INDEX``) next to the h5ad. The h5ad holds the RNA counts only.
"""
from __future__ import annotations

import gzip
import json
import os
import re
import shutil
import struct
import subprocess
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
GENOMES = {"GRCh38": "GRCh38_gencode_50", "GRCm38": "mm10_ucsc", "GRCm39": "mm39_ucsc"}  # obs.reference_genome -> directory
# h5ads without obs.reference_genome (the mouse kidney one) only name the organism: the candidates, in order of
# preference; the extent of the fragments decides (``pick_genome``).
TAXA = {"NCBITaxon:9606": ["GRCh38"], "NCBITaxon:10090": ["GRCm39", "GRCm38"]}
# A genome collection with one directory per genome (``<dir>/genome_fasta/genome.fa.fai`` plus the blacklist below).
# Chromosome names must match the fragments: GENCODE-style and UCSC.
ORGANISMS = Path(os.environ.get("CELLTOOLS_GENOMES_DIR", "/data/repository/organisms"))
BLACKLISTS = {"GRCh38_gencode_50": "akundaje/blacklist.bed", "mm10_ucsc": "annotation/blacklist.bed",
              "mm39_ucsc": "annotation/blacklist.bed"}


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


def paths(outdir: str | Path, entry: dict) -> dict[str, str]:
    """The files a multiome session needs, once the example is downloaded and its peaks are called."""
    d = folder(outdir, entry["id"])
    return dict(rna=str(d / FILE_NAMES["H5AD"]), fragments=str(d / FILE_NAMES["ATAC_FRAGMENT"]),
                peaks=str(d / "peaks" / "union.bed"), chrom_sizes=str(d / "chrom.sizes"))


def prepared(outdir: str | Path, entry: dict) -> bool:
    p = paths(outdir, entry)
    return Path(p["peaks"]).is_file() and Path(p["chrom_sizes"]).is_file()


def tbi_extents(tbi: str | Path) -> dict[str, int]:
    """Contig -> upper bound of the last position the tabix index covers (its linear index has one 16 kb slot per
    window up to the last fragment). Names follow a 36-byte header; the file is BGZF-compressed."""
    with gzip.open(tbi, "rb") as f:
        head = f.read(36)
        if head[:4] != b"TBI\x01":
            raise ValueError(f"{tbi}: not a tabix index")
        names = f.read(struct.unpack("<i", head[32:36])[0]).decode().split("\0")[:-1]
        extents = {}
        for name in names:
            for _ in range(struct.unpack("<i", f.read(4))[0]):  # bins: id, then chunks of two 8-byte offsets
                f.seek(4, 1)
                f.seek(16 * struct.unpack("<i", f.read(4))[0], 1)
            extents[name] = struct.unpack("<i", f.read(4))[0] * 16384
            f.seek(8 * (extents[name] // 16384), 1)
        return extents


def tbi_contigs(tbi: str | Path) -> list[str]:
    return list(tbi_extents(tbi))


def _chrom_sizes(genome: str) -> dict[str, int]:
    fai = ORGANISMS / GENOMES[genome] / "genome_fasta" / "genome.fa.fai"
    return {(c := line.split("\t"))[0]: int(c[1]) for line in fai.read_text().splitlines()}


def pick_genome(label: str, tbi: str | Path) -> str:
    """A ``GENOMES`` key from ``obs.reference_genome``, or from the organism (``TAXA``): the first candidate whose
    chromosomes are all long enough for the fragments."""
    if label in GENOMES:
        return label
    if label not in TAXA:
        raise ValueError(f"reference genome {label!r} is not mapped to a local genome (known: {', '.join(GENOMES)})")
    extents = tbi_extents(tbi)
    for genome in TAXA[label]:
        sizes = _chrom_sizes(genome)
        if set(extents) & set(sizes) and all(n - 16384 < sizes[c] for c, n in extents.items() if c in sizes):  # n is rounded up to a slot
            return genome
    raise ValueError(f"no local genome of {label} fits the fragments (contigs {list(extents)[:3]}, extents {list(extents.values())[:3]})")


def _column(g, name: str) -> list[str | None]:
    node = g[name]
    if hasattr(node, "keys"):  # categorical: a group of categories and codes
        cats = node["categories"].asstr()[:]
        return [None if c < 0 else str(cats[c]) for c in node["codes"][:]]
    return [str(v) for v in node.asstr()[:]]


def read_obs(h5ad: str | Path) -> tuple[list[str], list[str | None], str]:
    """Cell names, ``cell_type`` labels (None = unlabelled) and the genome label of an h5ad: the one
    ``obs.reference_genome``, else the organism (``uns.organism_ontology_term_id``)."""
    import h5py
    with h5py.File(h5ad, "r") as f:
        obs = f["obs"]
        if "reference_genome" in obs:
            genomes = {g for g in _column(obs, "reference_genome") if g}
            if len(genomes) != 1:
                raise ValueError(f"{h5ad}: expected one reference_genome, found {sorted(genomes) or 'none'}")
            label = genomes.pop()
        else:
            label = f["uns"]["organism_ontology_term_id"].asstr()[()]
        return _column(obs, obs.attrs["_index"]), _column(obs, "cell_type"), label


def write_clusters(path: Path, barcodes: list[str], labels: list[str | None]) -> int:
    """barcode<TAB>label for the labelled cells, labels reduced to ``[A-Za-z0-9_]``; returns the cell count."""
    rows = [(b, re.sub(r"[^A-Za-z0-9]+", "_", lab).strip("_")) for b, lab in zip(barcodes, labels) if lab]
    path.write_text("".join(f"{b}\t{lab}\n" for b, lab in rows))
    return len(rows)


def named_like(blacklist: Path, dest: Path, contigs: set[str]) -> Path:
    """Copy of a BED with its chromosome names as in ``contigs``: the mouse blacklists say ``1``, the genomes and the
    fragments ``chr1``, and MACS3 and the union step match names exactly. Intervals on other contigs are dropped."""
    with open(blacklist) as src, open(dest, "w") as out:
        for line in src:
            name, _, rest = line.partition("\t")
            name = next((n for n in (name, "chr" + name) if n in contigs), None)
            if name:
                out.write(f"{name}\t{rest}")
    return dest


def prepare(outdir: str | Path, entry: dict, threads: int | None = None) -> None:
    """Chromosome sizes and blacklist of the dataset's genome (from ``ORGANISMS``) and a union peak set: MACS3 per
    ``cell_type`` over the fragments, through ``cellPeakCall-atac``. Skipped when ``peaks/union.bed`` exists."""
    from cellTools._bin import find_binary
    d, p = folder(outdir, entry["id"]), paths(outdir, entry)
    if prepared(outdir, entry):
        return
    if not shutil.which("macs3"):
        raise OSError("macs3 is not on PATH (pip install macs3)")
    barcodes, labels, label = read_obs(p["rna"])
    genome = pick_genome(label, d / FILE_NAMES["ATAC_INDEX"])
    ref, blacklist = ORGANISMS / GENOMES[genome], ORGANISMS / GENOMES[genome] / BLACKLISTS[GENOMES[genome]]
    fai = ref / "genome_fasta" / "genome.fa.fai"
    if not fai.is_file() or not blacklist.is_file():
        raise OSError(f"{fai if not fai.is_file() else blacklist} not found (the genomes live in {ORGANISMS})")
    sizes = Path(p["chrom_sizes"])
    sizes.write_text("".join("\t".join(line.split("\t")[:2]) + "\n" for line in fai.read_text().splitlines()))
    known = {line.split("\t")[0] for line in sizes.read_text().splitlines()}
    contigs = tbi_contigs(d / FILE_NAMES["ATAC_INDEX"])
    if not known.intersection(contigs):
        raise ValueError(f"the fragments use chromosome names like {contigs[:3]}, {GENOMES[genome]} has {sorted(known)[:3]}")
    clusters = d / "clusters.tsv"
    write_clusters(clusters, barcodes, labels)
    blacklist = named_like(blacklist, d / "blacklist.bed", known)
    out, log = d / "peaks", d / "peakcall.log"
    shutil.rmtree(out, ignore_errors=True)
    cmd = [find_binary("cellPeakCall-atac-rs"), "--fragments", p["fragments"], "--clusters", str(clusters),
           "--chrom-sizes", p["chrom_sizes"], "--blacklist", str(blacklist), "--outdir", str(out), "--min-cells", "auto",
           "-p", str(threads or min(16, os.cpu_count() or 1))]
    with open(log, "w") as lg:
        code = subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT, check=False).returncode
    if code or not Path(p["peaks"]).is_file():
        tail = " | ".join(log.read_text().splitlines()[-3:])
        raise OSError(f"cellPeakCall-atac exited {code} without {Path(p['peaks']).name}: {tail}")


if __name__ == "__main__":
    if sys.argv[1:] != ["--refresh"]:
        sys.exit("usage: python -m cellTools.ui.server.examples --refresh")
    print(f"{refresh()} datasets written to {CATALOG}", file=sys.stderr)
