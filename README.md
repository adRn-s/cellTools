# scdeeptools: High-Performance Single-Cell Multi-Modal Analysis in Rust & Python

`scdeeptools` provides high-performance Rust core primitives and Python CLI wrappers for single-cell RNA, ATAC, and multiome (WNN) workflows, interoperable with Scanpy, AnnData, and Muon.

## Installation

```bash
uv pip install -e .
cargo build --release
```

## CLI Subcommands

- `scRNA`: Quality control, normalization, highly variable genes, PCA.
- `scQC`: ATAC fragment QC and cell barcode filtering.
- `scCountMatrix`: ATAC tile/peak count matrix generation.
- `scSpectral`: Cosine spectral embedding for ATAC.
- `scNeighbors`: kNN graph and graph connectivities.
- `scWNN`: Weighted Nearest Neighbor multi-modal integration.
- `scCluster`: Leiden clustering.
- `scEval`: Silhouette and ARI evaluation metrics.
