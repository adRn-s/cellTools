"""scGeneMatrix: cells x genes activity matrix via SnapATAC2 `make_gene_matrix` (needs the `snapatac2` extra).

SnapATAC2's gene region is not a plain gene-body window (counts differ from any window we could build), so we call it
instead of re-implementing it. Fragments input only; the matrix is written to Zarr like scCountMatrix output.
"""

import argparse
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-i", "--input", required=True, help="tabix-indexed fragments file")
    ap.add_argument("-o", "--output", required=True, help="output .zarr")
    ap.add_argument("--chrom-sizes", required=True, help="two-column chrom sizes file")
    ap.add_argument("--genes", required=True, help="GTF annotation")
    ap.add_argument("--upstream", type=int, default=2000)
    ap.add_argument("--downstream", type=int, default=0)
    ap.add_argument("--exclude-gene-body", action="store_true")
    ap.add_argument("--id-type", choices=["gene", "transcript"], default="gene")
    a = ap.parse_args()
    try:
        import snapatac2 as snap
    except ImportError:
        ap.exit(1, "scGeneMatrix needs SnapATAC2: pip install 'scdeeptools[snapatac2]'\n")
    sizes = dict(
        ln.split()[:2] for ln in Path(a.chrom_sizes).read_text().splitlines() if ln.strip()
    )
    ref = snap.pp.import_fragments(
        a.input,
        chrom_sizes={c: int(n) for c, n in sizes.items()},
        file=None,
        sorted_by_barcode=False,
        min_num_fragments=1,
    )
    g = snap.pp.make_gene_matrix(
        ref,
        a.genes,
        id_type=a.id_type,
        upstream=a.upstream,
        downstream=a.downstream,
        include_gene_body=not a.exclude_gene_body,
    )
    g.uns["standard"] = "snapatac2"
    g.write_zarr(a.output)
