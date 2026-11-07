# cellTools — Handoff for a New Agent Session

**Date:** 2026-11-06  
**Working directory:** `/scratch/local/nano/home/bioinfo/scdeeptools`  
**Package name:** `cellTools` (was `scdeeptools`, renamed in `ada5d33`)  
**Git remote:** `origin` → private `adRn-s/cellTools` (branch `master`)

---

## 1. Purpose and Layout

cellTools provides fast, composable CLI tools for single-cell chromatin and multiome data.  
scATAC first, multiome later. Output is native AnnData (Zarr v3) and MuData (H5MU), loadable in the scverse ecosystem (Scanpy, SnapATAC2, Muon) without conversion.

| Directory | Purpose |
| `rust/` | All Rust binaries (`scSplit-rs`, `scCountMatrix-rs`, `scQC-rs`, `scAlignmentSieve-rs`, `scFragCoverage-rs`, `scRNA-rs`, `scSpectral-rs`, `scNeighbors-rs`, `scWNN-rs`, `scCluster-rs`, `scEval-rs`, `scGeneMatrix-rs`). Built with `cargo build --release`. |
| `src/cellTools/` | Python wrappers (`scsplit.py`, `scountmatrix.py`, `scqc.py`, `scmudata.py`, `scrn.py`, `scspectral.py`, `scneighbors.py`, `scwnn.py`, `sccluster.py`, `sceval.py`, `scalignmentsieve.py`, `scfragcoverage.py`, `scgenematrix.py`). Thin: locate the `-rs` binary in `../rust/target/release/`, forward argv, propagate exit code. |
| `[project.scripts]` | 14 entry points (`scSplit`, `scCountMatrix`, `scGeneMatrix`, `scQC`, `scMuData`, `scAlignmentSieve`, `scFragCoverage`, `scRNA`, `scSpectral`, `scNeighbors`, `scWNN`, `scCluster`, `scEval`). |

---

## 2. Tool Status Table

| Tool | Binary | Wrapper | Gate Test | Gate Result |
|------|--------|---------|-----------|-------------|
| `scSplit` | `split.rs` | `scsplit.py` | `tests/test_scsplit.py` (11 tests) | PASS — 1000 clusters at soft limit 256; 7.5 GB BAM split 23 min verified |
| `scCountMatrix` | `main.rs` | `scountmatrix.py` | `tests/test_sccountmatrix_gate.py` | PASS — SnapATAC2 rules default; full 7 GB BAM 18 s, 2.2 GiB RSS; corr 0.9999998 vs 10x fragments; TSS var columns gate |
| `scQC` | `qc.rs` | `scqc.py` | `tests/test_scqc_gate.py` | PASS — FRiP & TSSE corr ≥ 0.99, median ratio 1.0 vs SnapATAC2 on PBMC chr21 slice; brute-force reference test |
| `scMuData` | (Python only) | `scmudata.py` | `tests/test_scmudata_gate.py` | PASS — inner/outer join, barcode_summary; synthetic + real PBMC gate |
| `scAlignmentSieve` | `alignment_sieve.rs` | `scalignmentsieve.py` | (no separate gate) | Committed `83fa381` — filters work, `--offset` matches Python `--ATACshift` on chr21 subset (documented CIGAR differences kept); `--extend-reads` / `--center-reads` implemented |
| `scFragCoverage` | `frag_coverage.rs` | `scfragcoverage.py` | `tests/test_scfragcoverage_gate.py` | PASS — per-cluster bigWig/bedGraph, CPM/RPKM/None, ~7-10 s/cluster |
| `scRNA` | `rna.rs` | `scrna.py` | `tests/test_scrna_cli.py` | PASS — 10,045 cells, 32,847 genes, 2000 HVG, PC \|corr\| ≥ 0.99 vs scanpy on brain10k |
| `scSpectral` | `spectral.rs` | `scspectral.py` | (gate on brain10k) | Eigenvalues within ~1.7% of SnapATAC2 on brain10k (30 power iterations) |
| `scNeighbors` | `neighbors_main.rs` | `scneighbors.py` | `tests/test_graph_cli.py` | PASS — exact & HNSW kNN, recall ≥ 0.98; UMAP connectivities; Leiden 2-clique test |
| `scWNN` | `wnn_main.rs` | `scwnn.py` | `tests/test_graph_cli.py` | PASS — weights corr 0.94, edge Jaccard 0.86 vs muon on synthetic |
| `scEval` | `eval_main.rs` | `sceval.py` | `tests/test_graph_cli.py` | PASS — silhouette, ARI, NMI, modularity, DB, CH; rejects single cluster |
| `scGeneMatrix` | `gene_matrix.rs` | `scgenematrix.py` | (gate on PBMC chr21) | PASS — entry-for-entry equality with SnapATAC2 `make_gene_matrix` on chr21 slice |
---

## 3. Verified Numbers (Reference)

### GATE_C.md (PBMC 3k full fragments, 467 MB, `-p 128`)

| Mode | Cells | Features | Non-zero | Wall | Peak RSS | Store |
|------|-------|----------|----------|------|----------|-------|
| 500 bp tiles | 462,221 | 6,085,107 | 51,410,579 | 15.3 s | 3.42 GiB | 190.4 MiB |
| Peaks (BED) | 2,711 | 98,315 | 19,287,967 | 3.6 s | 1.01 GiB | 55.7 MiB |
| TSS (±2 kb) | 2,711 | 60,005 | 17,649,607 | 5.5 s | 0.90 GiB | 44.7 MiB |

### brain10k Reference (`docs/tutorials/brain10k_reference.tsv`)

No doublet removal on either side (sc10k rerun without scrublet).

| Modality | Metric | Value |
|----------|--------|-------|
| RNA | cells_after_qc | 10,045 |
| RNA | n_genes_after_qc | 32,847 |
| RNA | n_hvg | 2000 |
| RNA | leiden_clusters | 30 |
| ATAC | cells_imported | 10,215 |
| ATAC | cells_after_qc | 9,716 |
| ATAC | leiden_clusters | 19 |
| Multiome | cells_intersection | 9,509 |
| Multiome | wnn_leiden_clusters | 26 |

**ARI vs Azimuth broad**  
RNA leiden 0.1723, RNA marker 0.7012 | ATAC leiden 0.138, ATAC marker 0.6916 | WNN leiden 0.1472 (n=9,509)

**Silhouettes (multiome)**  
RNA leiden on RNA PCA: 0.1244 | RNA leiden on ATAC spectral: 0.0412 | ATAC leiden on RNA PCA: 0.0018 | ATAC leiden on ATAC spectral: 0.1612 | WNN leiden on RNA PCA: 0.1246 | WNN leiden on ATAC spectral: 0.1854

**Wall time / peak RSS (memray, 16 threads)**  
RNA: 87 s / 2.2 GiB | ATAC: 1078 s / 5.77 GiB (memray inflates `import_fragments` + `wnn_neighbors`) | Multiome: 112 s / 3.25 GiB

**Stage-wise parity vs scverse (`docs/benchmarks/stage_parity.py`, gates replace cluster-count tolerances)**
Cluster count (RNA 30±3, ATAC 19±3, WNN 26±3) cannot see per-cell neighbourhood changes, so gates now compare each stage on shared cells against Leiden's own seed-noise floor.

| Stage | Metric | Value | Gate |
|---|---|---|---|
| RNA | min per-PC \|corr\| (30 PCs) | 0.9996 | 0.99 |
| RNA | exact-kNN recall (scverse graph: 0.978) | 0.9973 | 0.95 |
| RNA | edge Jaccard of connectivities | 0.916 | 0.90 |
| ATAC | components (scverse = ours) | 27 = 27 | equal |
| ATAC | min canonical corr of spectral subspaces | 0.9999 | 0.99 |
| ATAC | exact-kNN overlap | 0.985 | 0.95 |
| WNN | edge Jaccard (muon seed-to-seed: 0.843-0.849) | 0.858 | 0.83 |
| WNN | RNA weight corr (muon seed-to-seed: 0.942-0.947) | 0.935 | 0.92 |
| RNA | modularity on our graph vs igraph 10-seed min (min 0.8609, mean 0.8814, max 0.8960) | 0.8781 | min - 0.01 |
| RNA | ARI vs scverse labels (igraph 10 seeds: min 0.622, mean 0.727, max 0.854) | 0.785 | igraph min |
| ATAC | modularity (igraph min 0.8831, mean 0.8891, max 0.8960) | 0.8870 | min - 0.01 |
| ATAC | ARI vs scverse labels (igraph 10 seeds: min 0.551, mean 0.614, max 0.688) | 0.596 | igraph min |
| WNN | modularity (igraph min 0.8710, mean 0.8837, max 0.8940) | 0.8794 | min - 0.01 |
| WNN | ARI vs scverse labels (igraph 10 seeds: min 0.667, mean 0.711, max 0.764) | 0.738 | igraph min |

`scCluster` uses the `single-clustering` crate with `--restarts 10` (best modularity kept); the old `leiden-rs` crate scored RNA ARI 0.605 vs scverse and mean Q 0.756 against igraph 0.767 and was replaced. Clustering gates run igraph Leiden (10 seeds) on the graph `scCluster` clustered, so seed noise sets the bar instead of cluster counts. Run: `uv run python docs/benchmarks/stage_parity.py --scverse ../sc10k/results --ours <bench dir>/rep1` (`hdf5plugin` is needed to read the SnapATAC2 file; 30 s). Cause of the earlier ATAC divergence: `select_features` ranked tiles by non-zero cell count instead of total fragment count, giving 28 components with unstable tail eigenvectors and kNN overlap 0.86. Independent Seurat/Signac reference: `../r10k` (`PLAN.md`; results in `r10k/results`). RNA only is comparable: kNN overlap sv-ours 0.997, sv-Seurat 0.994, ours-Seurat 0.995; Seurat ATAC uses Cell Ranger peaks, not tiles.

**Cluster-count tolerances for gates (superseded by the table above, kept for coarse smoke checks)**
RNA 30±3, ATAC 19±3, WNN 26±3

---

## 4. Environment Facts

- **No system libhdf5** — HDF5 1.10.7 is built statically via `hdf5-sys` with features `["static", "zlib"]`. Verified offline build in 43 s; reads brain10k `filtered_feature_bc_matrix.h5` (gzip+shuffle, shape [168733, 10261]).
- **Rust fetch** — `rust/.cargo/config.toml` sets `net.git-fetch-with-cli = true` because cargo's git auth failed on this host.
- **data/ is gitignored** — PBMC 3k and brain10k live here. Gate tests skip when paths missing.
- **sc10k reference** — `/scratch/local/nano/home/bioinfo/sc10k` (commit 178ee38). Do not edit sc10k scripts; it provides the dirty baseline numbers.
- **How to test**
  ```bash
  # Fast suite (CI)
  uv run --extra test pytest -q --ignore=tests/test_scmudata_gate.py --ignore=tests/test_sccountmatrix_gate.py

  # Gate tests (need data/)
  uv run --extra test pytest -q tests/test_sccountmatrix_gate.py
  uv run --extra test pytest -q tests/test_scmudata_gate.py
  uv run --extra test pytest -q tests/test_scqc_gate.py
  uv run --extra test pytest -q tests/test_scfragcoverage_gate.py
  # brain10k gate: tests/test_brain10k_gate.py (planned, not yet created)

  # Rust tests
  cargo test --release --manifest-path rust/Cargo.toml
  ```
- **CI** — `.github/workflows/ci.yml` runs lint, cargo build, cargo test, fast pytest. `.github/workflows/notebooks.yml` runs `pbmc_qc.ipynb` monthly (cached 125 MB download). brain10k notebooks are local-only.

---

## 5. Decisions That Are Easy to Undo by Accident

1. **Default counting rules = SnapATAC2** (`--standard snapatac2`). ArchR is opt-in. Gate tests encode this.
2. **Gene join key = `gene_ids`**. scanpy `var_names` mixes symbols and IDs; `gene_ids` is stable.
3. **scAlignmentSieve keeps the CB tag and the original CIGAR/SEQ**. Python `alignmentSieve --ATACshift` rewrites clipped reads and drops CB. The differences are documented and intentional.
4. **No doublet removal** on either side. The `brain10k_reference.tsv` reflects the no-scrublet rerun.
5. **TSSE formula in `qc.rs`**: promoter = `[TSS-2000, TSS+2000]`, centre = 11 bp (±5), flank = 100 bp, score = `(centre/width) / (flank/200 + 0.1)`. This differs from SnapATAC2's definition. The gate test reports the discrepancy (median 12.9 vs 16.1) but the FRiP gate and brute-force TSS gate pass.

---

## 6. Open Items (Ordered by Blocker Severity)

### 6.1 deepTools dependency (BLOCKER)
**The pin `cfaee38d` is from PR #1485, which was reverted.** It is reachable via GitHub PR refs but not on `origin/master`.  
cellTools `rust/Cargo.toml` line 32:  
```toml
hp = { package = "deeptools-core", git = "https://github.com/deeptools/deepTools", rev = "cfaee38dd663cc28cf674d3495b72c584e2eea34", default-features = false }
```
PR #1493 (open) makes only `normalization` public. The modules cellTools uses — `filtering` (`Alignmentfilters`, `BlacklistIndex`), `covcalc`, `filehandler` (`read_bedfile`, `write_covfile`), `alignmentsieve` (`apply_shift`, `ShiftRefusal`) — become private. `scale_factor` signature changes (6 args, not 8).  
**What is needed:** a follow-up upstream PR that re-exposes those items, or vendor the required code. Without this, you cannot update the pin or publish a release.

### 6.2 Missing `tests/test_brain10k_gate.py`
Planned in step 7 of the whole-plan doc. Should follow the pattern of `test_sccountmatrix_gate.py`: skip when `data/brain10k` missing, assert reference agreement within tolerances.

### 6.3 TSSE documentation conflict
- `PLAN.md` row 3 says "follow SnapATAC2 v2.10.0".
- `qc.rs` constants (WINDOW=2000, FLANK=100, HALF=5) produce a different TSSE.
- `docs/benchmarks/qc_compare.csv` shows Pearson=1.0, median_ratio=1.0 for TSS_enrichment — but that was the old run with different data.
- The whole-plan log (step 3) documents the discrepancy: scQC 9,604 cells vs ref 9,716 (−1.15%), cause TSSE definition (median 12.9 vs 16.1).
- **Action:** Update docs to match the code, or port SnapATAC2's TSSE definition. Either is a follow-up; not blocking.

### 6.4 Small leftovers
- Type hints in `src/cellTools/scsplit.py` (`_safe`, `read_clusters`, `main`).
- GENCODE v32 citation in `DATA.md:53` (blocked: 10x reference notes unavailable).
- Rust warnings in `alignment_sieve.rs`: unused imports `BlacklistIndex`, `covcalc`, `std::path::Path`.
- `ubuntu-latest` moving to Ubuntu 26 (CI annotation).

---

## 7. Pointers

| File | Purpose |
|------|---------|
| `docs/SPEC.md` | Behaviour contract — update in the same commit as any behaviour change. |
| `docs/DATA.md` | Dataset descriptions, URLs, barcode namespace, derived files. |
| `docs/GATE_C.md` | Release-build timings on full PBMC 3k fragments. |
| `docs/tutorials/brain10k_reference.tsv` | Dirty baseline numbers for gates. |
| `docs/tutorials/brain10k_multiome.ipynb` | Whole-genome tutorial (replaces old `brain10k_qc.ipynb`). |
| `docs/benchmarks/brain10k_vs_scverse.ipynb` | QC comparison notebook (FRiP/TSSE). |
| `docs/benchmarks/brain10k_pipeline_vs_scverse.ipynb` | Pipeline comparison (cells, clusters, silhouette, ARI, UMAPs). |
| `docs/benchmarks/bench.py` / `bench_pipeline.py` | Re-run scripts for the benchmark notebooks. |

---

## 8. Quick Start for the New Agent

```bash
cd /scratch/local/nano/home/bioinfo/scdeeptools

# Build Rust binaries (takes ~2 min on 128 threads)
cargo build --release --manifest-path rust/Cargo.toml

# Run fast test suite (CI parity)
uv run --extra test pytest -q --ignore=tests/test_scmudata_gate.py --ignore=tests/test_sccountmatrix_gate.py

# If data/ is present, run a gate test
uv run --extra test pytest -q tests/test_scqc_gate.py
```

If `cargo build` fails on the `hp` dependency, that's the blocker in 6.1. Do not spend time on anything else until it is resolved.