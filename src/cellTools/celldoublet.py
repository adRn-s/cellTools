"""cellDoublet: doublet detection that picks the algorithm from the input stores.

Each ``-i`` is an AnnData Zarr store:

* an cellRNA store (has ``layers/counts`` and ``var/highly_variable``) runs ``cellDoublet-rna``;
* any other store is taken as an ATAC count matrix (``X`` = raw counts, as written by
  ``cellCountMatrix-atac``) and runs ``cellDoublet-atac``, or ``cellDoublet-amulet`` with
  ``--atac-method amulet --fragments FILE``;
* one RNA plus one ATAC store (the same cells) runs both independently and combines the calls with
  ``cellDoublet-multiome``, then splits both original stores by the combined call.

``--modality`` overrides the detection for a single input. Nothing here uses clustering, labels or
any other downstream result.

One input: ``-o`` is the kept store (``<stem>.doublets.zarr`` and the score tables sit next to it).
Two inputs: ``-o`` is a directory holding ``rna.zarr``, ``atac.zarr`` (kept cells), their
``*.doublets.zarr``, ``multiome.tsv`` and the per-modality results in ``per_modality/``.
"""
import argparse
import shlex
import subprocess
import sys
from pathlib import Path

from cellTools._bin import find_binary


def detect(path) -> str:
    """Classify an input as ``"rna"`` or ``"atac"``; exit with a hint for anything else."""
    p = Path(path)
    if p.is_file():
        name = p.name.lower()
        if name.endswith(".h5") or name.endswith(".h5ad"):
            sys.exit(f"cellDoublet: {p} is not an AnnData Zarr store: run cellRNA (10x .h5 -> Zarr) first")
        if name.endswith(".h5mu"):
            sys.exit(f"cellDoublet: {p} is a MuData file: pass the RNA and ATAC Zarr stores as two -i instead")
        if ".tsv" in name or name.endswith(".bed.gz"):
            sys.exit(f"cellDoublet: {p} looks like a fragments file: pass it with --fragments and the ATAC Zarr store with -i")
        sys.exit(f"cellDoublet: {p}: unrecognised input (expected an AnnData Zarr directory)")
    if not p.is_dir() or not ((p / "zarr.json").exists() or (p / ".zgroup").exists()):
        sys.exit(f"cellDoublet: {p}: not a Zarr store")
    has_counts = (p / "layers" / "counts").exists()
    has_hvg = (p / "var" / "highly_variable").exists()
    if has_counts and has_hvg:
        return "rna"
    if has_counts:
        sys.exit(f"cellDoublet: {p} has layers/counts but no var/highly_variable: not an cellRNA store (use --modality to force)")
    return "atac"


def _run(binary, args):
    cmd = [find_binary(binary), *map(str, args)]
    print("cellDoublet: running " + " ".join(shlex.quote(c) for c in cmd), file=sys.stderr, flush=True)
    r = subprocess.run(cmd, check=False)
    if r.returncode != 0:
        sys.exit(r.returncode)


def _parser():
    ap = argparse.ArgumentParser(prog="cellDoublet", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", action="append", required=True, metavar="ZARR",
                    help="AnnData Zarr store; give one, or one RNA and one ATAC store of the same cells")
    ap.add_argument("-o", "--output", required=True, help="kept-cells store (one input) or output directory (two inputs)")
    ap.add_argument("--modality", choices=["auto", "rna", "atac"], default="auto", help="override detection (single input only)")
    ap.add_argument("--atac-method", choices=["matrix", "amulet"], default="matrix",
                    help="ATAC algorithm: matrix (Scrublet-style on the count matrix) or amulet (needs --fragments)")
    ap.add_argument("--fragments", help="fragments.tsv[.gz] sorted by chromosome, for --atac-method amulet")
    ap.add_argument("--mode", choices=["any", "both", "rank"], default="any", help="multiome combination rule")
    ap.add_argument("--expected-doublet-rate", type=float, help="forwarded to the RNA/ATAC matrix tools and to --mode rank")
    ap.add_argument("--threshold", help="forwarded to the RNA/ATAC matrix tools: auto (valley, expected rate when there is none), valley, expected or a number")
    ap.add_argument("--n-neighbors", help="forwarded to the RNA/ATAC matrix tools: a number or auto")
    ap.add_argument("--min-fragments", help="forwarded to cellDoublet-amulet: a number or auto")
    ap.add_argument("--q-threshold", type=float, help="forwarded to cellDoublet-amulet")
    ap.add_argument("--seed", type=int, help="forwarded to the RNA/ATAC matrix tools")
    ap.add_argument("-p", "--threads", type=int, help="forwarded to the RNA/ATAC matrix tools")
    ap.add_argument("-v", action="count", default=0, help="more stderr from every tool run: -v checkpoints and stage times, -vv all progress details")
    ap.add_argument("--rna-args", default="", help="extra flags for cellDoublet-rna, as one quoted string")
    ap.add_argument("--atac-args", default="", help="extra flags for the ATAC tool, as one quoted string")
    return ap


def _opt(flag, value):
    return [] if value is None else [flag, value]


def main(argv=None):
    ap = _parser()
    a = ap.parse_args(sys.argv[1:] if argv is None else argv)
    if len(a.input) > 2:
        ap.error("at most two inputs (one RNA and one ATAC store)")
    if a.atac_method == "amulet" and not a.fragments:
        ap.error("--atac-method amulet needs --fragments")
    if a.fragments and a.atac_method != "amulet":
        ap.error("--fragments is only used with --atac-method amulet")
    if a.min_fragments and a.atac_method != "amulet":
        ap.error("--min-fragments is only used with --atac-method amulet")
    if a.modality != "auto" and len(a.input) != 1:
        ap.error("--modality applies to a single input")

    kinds = [a.modality if a.modality != "auto" else detect(i) for i in a.input]
    for path, kind in zip(a.input, kinds):
        print(f"cellDoublet: {path}: {kind}", file=sys.stderr)
    if len(kinds) == 2 and sorted(kinds) != ["atac", "rna"]:
        sys.exit(f"cellDoublet: two inputs must be one RNA and one ATAC store (detected {kinds})")

    matrix_common = (
        _opt("--expected-doublet-rate", a.expected_doublet_rate) + _opt("--threshold", a.threshold)
        + _opt("--n-neighbors", a.n_neighbors) + _opt("--seed", a.seed) + _opt("-p", a.threads)
    )
    rna_extra, atac_extra = shlex.split(a.rna_args), shlex.split(a.atac_args)
    verbose = ["-v"] * a.v

    def atac_cmd(inp, out):
        if a.atac_method == "amulet":
            return "cellDoublet-amulet-rs", ["-i", inp, "-f", a.fragments, "-o", out, *_opt("--q-threshold", a.q_threshold), *_opt("--min-fragments", a.min_fragments), *verbose, *atac_extra]
        return "cellDoublet-atac-rs", ["-i", inp, "-o", out, *matrix_common, *verbose, *atac_extra]

    def rna_cmd(inp, out):
        return "cellDoublet-rna-rs", ["-i", inp, "-o", out, *matrix_common, *verbose, *rna_extra]

    if len(kinds) == 1:
        binary, args = (rna_cmd if kinds[0] == "rna" else atac_cmd)(a.input[0], a.output)
        _run(binary, args)
        return

    inputs = dict(zip(kinds, a.input))
    out = Path(a.output)
    (out / "per_modality").mkdir(parents=True, exist_ok=True)
    per = out / "per_modality"
    _run(*rna_cmd(inputs["rna"], per / "rna.zarr"))
    _run(*atac_cmd(inputs["atac"], per / "atac.zarr"))
    _run("cellDoublet-multiome-rs", [
        "--rna-scores", per / "rna.doublet_scores.tsv", "--atac-scores", per / "atac.doublet_scores.tsv",
        "-o", out / "multiome.tsv", "--mode", a.mode, *_opt("--expected-doublet-rate", a.expected_doublet_rate),
        "--rna-store", inputs["rna"], "--rna-output", out / "rna.zarr",
        "--atac-store", inputs["atac"], "--atac-output", out / "atac.zarr", *verbose,
    ])


if __name__ == "__main__":
    main()
