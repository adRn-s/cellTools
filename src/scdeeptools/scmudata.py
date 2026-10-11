import argparse
import mudata
import anndata
from pathlib import Path

def main(argv=None):
    p = argparse.ArgumentParser(prog="scMuData", description="Consolidate ATAC and RNA into MuData.")
    p.add_argument("-a", "--atac", required=True, help="ATAC Zarr")
    p.add_argument("-r", "--rna", required=True, help="RNA H5AD")
    p.add_argument("-o", "--output", required=True, help="Output .h5mu")
    
    args = p.parse_args(argv)
    
    # Load
    adata_atac = anndata.read_zarr(args.atac)
    adata_rna = anndata.read_h5ad(args.rna)
    
    # Consolidate
    mdata = mudata.MuData({"atac": adata_atac, "rna": adata_rna})
    
    # Save
    mdata.write_h5mu(args.output)
    print(f"Consolidated MuData saved to {args.output}")

if __name__ == "__main__":
    main()
