# scdeeptools plan

Phased. One phase at a time; each ends with a gate that must pass before the next starts.
Update status here when a phase changes state. Spec is in `SPEC.md`. Test data: `DATA.md`.

| # | Phase | Status |
|---|---|---|
| 1 | `scSplit` (Python prototype) | closed 2026-10-10 |
| 2 | `scCountMatrix` -> AnnData Zarr | closed 2026-10-10 |
| 3 | `scQC` | closed 2026-10-10 |
| 4 | `scMuData` (Multiome) | closed 2026-10-10 |
| 5 | Extract `deeptools-core` from deepTools | planned |
| 6 | Alignment layer on core: `scAlignmentSieve`, Rust `scSplit`, per-cluster coverage | planned |

## Phase 1: scSplit (closed)

Python + pysam. Per-cluster BAM or fragments. 8 tests (`tests/test_scsplit.py`), ruff clean.
**Gate result (2026-10-10, `pbmc_granulocyte_sorted_3k`, 2,711 cells, 8 Cell Ranger graphclust clusters):**

| Step | Result |
|---|---|
| `scSplit` fragments (467 MB in) | 8 files, 368 MB, 2 min 20 s, peak RSS 39 MB; 39.2 M lines written |
| `scSplit` BAM (7.5 GB in) | 8 BAMs + indexes, 6.1 GB, **wall 23 min 37 s**, peak RSS 34 MB (`split_bam_timed/`) |
| `scSplit`, 1000 clusters | wall 2 min 33 s, peak RSS 226 MB, all 1000 files, 39,182,450 lines. Soft `RLIMIT_NOFILE` was 256; `raise_nofile` raised it to 65536 |
| `bamCoverage` (CPM, bin 50, 8 threads) x 8 | 93 s total, 8 bigWigs |
| `computeMatrix reference-point` + `plotHeatmap` on 4,802 random 10x peaks | ran; 8 panels, central peak in each, no blank panel (visual read of the PNG by a vision model, not a quantitative check) |

**Phase 1 closed 2026-10-10.** The open items are now resolved:

1. BAM timing: measured above (23 min 37 s single pass). Slow enough that Phase 6 item 2 (Rust
   `scSplit`) is justified for the BAM path.
2. Per-cluster counts: verified against an independent `zcat | awk` count: all 8 clusters match
   exactly, totals 39,182,450 both ways; the 1000-cluster run wrote the same total.
3. Many-cluster behaviour: 1000 clusters run with soft fd limit 256 (subprocess + `preexec_fn`).
   `raise_nofile` (tests in `tests/test_scsplit.py`; the raise test fails when the raise is
   disabled) lifted the limit to the hard one; run succeeded. >65,000 clusters not tested.
4. Heatmap: kept as a visual check (vision-model read), not made quantitative.

Findings: the barcode namespace trap is in DATA.md. With the wrong barcodes `scSplit` matches nothing,
prints no counts and exits 1 (after 34 s), which is the documented behaviour.

## Phase 2: scCountMatrix

Rust crate `scdeeptools-rs` (new, in this repo under `rust/`), deps `anndata`
0.7 + `anndata-zarr` 0.2 (scverse/anndata-rs), `rust-htslib`, `rayon`.
Steps:
1. **Spike: done 2026-10-10** (throwaway code deleted; results below).
2. Counting rule: **decided 2026-10-10**, Tn5 insertions, and ArchR is the reference for judgement calls (SPEC, "ArchR as reference"). Binarize: default raw counts, `--binarize` flag (off by default) gives ArchR's 0/1; decided 2026-10-10.
3. Fragment reader (tabix) + BAM reader (`CB` tag), contigs in parallel. Test slice for the gate: `chr21_cells.fragments.tsv.gz` (DATA.md). Reader decision (user, 2026-10-10): `rust-htslib` for both fragments (tabix) and BAM, so the crate shares one htslib stack with deepTools (phase 5). Needs `libclang` (installed on this host). A `noodles` reader was used briefly and passed the gate; it was removed.
4. Feature sets: fixed bins, peaks BED, TSS windows from GTF.
5. Merge per-contig (cell, feature, count) triples into CSR; write Zarr.
6. Python wrapper entry point `scCountMatrix`, docs, tests.

**Spike result.** `anndata` 0.7.0 + `anndata-zarr` 0.2.0 (needs `nalgebra-sparse` **0.11**, not 0.10) wrote a
3 x 4 `uint32` CSR store with obs/var names; `anndata` 0.13.4 + `zarr` 3.4.1 read it back identical.
Scanpy `calculate_qc_metrics(percent_top=None)` ran on it and `write_h5ad` round-tripped (`.h5ad` export works).
- Format on disk: **Zarr v3** (`zarr.json`), `X/{data,indices,indptr}` with `sharding_indexed` codec. `X` attrs `encoding-type: csr_matrix`.
- **Compatibility limit:** `anndata` 0.10.9 + `zarr<3` fails to open it (`PathNotFoundError`). Consumers need a Zarr-v3-capable
  `anndata`; the first version that supports it was not determined. State this in the user docs.
- Not yet checked: SnapATAC2 read, the `uns`/`obsm` slots the crate leaves empty, chunk size at real scale (the toy shows
  one chunk of 4), dtype `uint32` kept end to end, writing row blocks in a streaming way (`set_x_from_iter`).
- API used (anndata-rs): `AnnData::<Zarr>::new(path)`, `set_x(ArrayData::from(DynCsrMatrix::from(csr)))`,
  `set_obs_names` / `set_var_names(DataFrameIndex::from(Vec<String>))`, `close()`. `scanpy` `calculate_qc_metrics`
  with default `percent_top` raised `IndexError` on 4 features; that is the toy size, not the store.

**Progress log (2026-10-10, not a result until the gate below passes):**
- `rust/` crate `scdeeptools-rs`, binary `scCountMatrix` (`rust/src/{main,count,features}.rs`), builds with `cargo build`.
  Fragment reading: `rust-htslib` 1.0.1 `tbx` (`scan_fragments` in `count.rs` is the only tabix code; 16 tests pass unchanged after
  the switch from `noodles`, 2026-10-10). Gz GTF via `flate2`. BAM path and streaming CSR write are NOT done.
- Feature sets (one of, clap group): tiles `--bins N` (default 500), peaks `--peaks` (BED3+), TSS `--tss` (GTF, `--flank` 2000).
  **Done 2026-10-10, gate tests added; results below are unverified in release build.**
- First run on `chr21_cells.fragments.tsv.gz` with `--chrom-sizes data/reference/GRCh38.chrom.sizes -p 4`:
  2,707 cells x 6,085,107 tiles, 518,778 non-zero, ~19 s wall (debug build, incl. cargo). 2,707 < 2,711 cells because 4 cell
  barcodes have no chr21 fragments (not checked).
- Independent reference: `tests/reference_counts.py` (pure Python, transcribed from ArchR source).
  **Gate (b) passed on chr21 (2026-10-10): Rust == reference, 518,778 entries, 893,214 insertions, exact dict equality**;
  `--binarize` gives the same sparsity pattern with all ones. Both checked in `tests/test_sccountmatrix_gate.py` (skips if data/binary absent).
  Store reads in `anndata` 0.13.4 (`uns` has tool, tool_version, tile_size, binarized, source; `X` uint32).
- Columns cover every contig in `--chrom-sizes` (6.1 M tiles for 194 contigs at 500 bp) though only chr21 has data. Open: restrict
  var axis to contigs in the tabix index? Not changed here (would change tile output shape; kept bit-identical).
- Peaks and TSS (chr21, `-p 4`, debug build, incl. startup): peaks 1,226 peaks (chr21 rows of the 10x BED), 2,707 cells x 1,226,
  214,841 nnz, 2.1 s, 44 MB RSS. TSS: GENCODE v32, 60,005 genes on chr21 kept (604 gene records dropped as unknown/excluded
  contigs), 2,707 x 60,005, 182,607 nnz, 12.1 s, 82 MB RSS. Tiles re-timed: 18.8 s, 1.79 GB RSS.
- Peaks: ArchR `MatrixFeatures.R` (addPeakMatrix) read: strand ignored, insertion = width-1 range, closed `findOverlaps`,
  every overlapping peak gets +1 (double assignment). Deviation: no `ceiling = 4` cap. TSS: fixed window, not ArchR gene model.
- Tests (`tests/test_sccountmatrix_gate.py`): tiles 2 (unchanged), peaks 4 (reference equality, binarize, overlap of two peaks
  on synthetic tabix, unknown-contig drop), TSS 2 (reference equality, binarize), flag conflict 1, duplicate peak name 1: 10 pass.
- Still open in Phase 2: BAM input, SnapATAC2 read check, gate (c) timing on full data (only chr21 measured), Python wrapper,
  release-build timings, var `gene_name`/`chrom`/`tss`/`strand` columns for TSS (index only now).

**BAM path (2026-10-10), chr21 of the multiome BAM, debug build, `-p 4`:**
- Rust output equals the independent pysam reference (`reference_bam_counts` in `tests/reference_counts.py`, transcribed from ArchR) exactly, in both
  the literal-ArchR mode (932,238 entries) and `--min-mapq 30 --drop-duplicates` (594,759 entries). Also checked on a hand-derived synthetic BAM
  (offsets, reverse mate, non-proper pair, no-CB, duplicate, low MAPQ, end < start). 3 BAM tests in `tests/test_sccountmatrix_gate.py`.
- Against the 10x fragments for the same cells (`--min-mapq 30 --drop-duplicates`): 896,300 vs 893,214 insertions; 515,648 of 518,778 fragment
  keys (99.4%) have equal counts. Not equal: 10x applies its own dedup/filters that we do not replicate. Not investigated further.
- Literal ArchR defaults (no dedup, no MAPQ filter) count 932,238 entries vs 518,778 from fragments, because the BAM holds duplicate-flagged reads
  (1,115,373 of 3,313,374 on chr21). This is why the BAM filters exist and are documented.
- Done (2026-10-10): timing on the full 7.5 GB BAM (27.0 s wall / 3.12 GiB RSS). Read-name barcodes (ArchR default) are not supported, only tags.

**Phase 2 closed 2026-10-10.**

**Gate (a), checked 2026-10-10** (SnapATAC2 2.10.0 installed in `.venv`):
- Scanpy / `anndata` 0.13.4: reads the Zarr store directly (all runs below).
- **SnapATAC2 2.10.0 does NOT read the Zarr store**: `snapatac2.read(<dir>.zarr)` panics with
  `H5Fopen ... Is a directory`; it is HDF5-only. Route: `anndata.read_zarr(...).write_h5ad(...)`, then
  `snapatac2.read(file.h5ad)` works (chr21 slice: 2,707 x 6,085,107, `uint32`) and `snap.pp.select_features(n_features=5000)` ran.
  Decision (user, 2026-10-10): keep the hop. A native `--format h5ad` writer (the `anndata-hdf5` crate exists) is not planned.

**Gate (b):** passed, see progress log above.

**Gate (c), first release-build numbers, full 467 MB fragments** (run by subagent `GateC`; details and commands in
`docs/GATE_C.md`; host `nproc` = 128, `-p 128`, build 2 min 02 s). I re-ran the peaks mode myself afterwards: 3.44 s wall,
1.05 GB peak RSS, same 2,711 x 98,315 and 19,287,967 non-zero.

| Mode | Cells x features | non-zero | Wall | Peak RSS | Store | Python read |
|---|---|---|---|---|---|---|
| 500 bp tiles, no whitelist | 462,221 x 6,085,107 | 51,410,579 | 15.3 s | 3.42 GiB | 190 MiB | OK, uint32 |
| `--peaks` (10x BED) + cell whitelist | 2,711 x 98,315 | 19,287,967 | 3.6 s | 1.01 GiB | 56 MiB | OK, uint32 |
| `--tss` GENCODE v32, flank 2000, + whitelist | 2,711 x 60,005 | 17,649,607 | 5.5 s | 0.90 GiB | 45 MiB | OK, uint32 |

Notes: 462,221 rows without a whitelist are every barcode seen (2,711 are called cells); 154 `--chrom-sizes` contigs are not in the
tabix index and are counted as empty; 4 peaks and 604 genes were dropped (contig excluded or unknown). Only one run per mode, on a
128-core host with a warm file cache: not a scaling study. No target is set from this yet.
**Not done for gate (c):** a single-thread baseline and a throughput target; the 3.4 GiB tiles RSS comes from holding
per-contig key vectors and has no reduction plan.

## Phase 3: scQC

TSS enrichment, FRiP, fragment-size distribution, nucleosome signal -> `obs`.
1. Write metric definitions + references in SPEC before coding.
2. Implement on top of the Phase 2 reader/feature code.
**Gate:** values agree with SnapATAC2 (or ArchR) on one dataset within a
stated tolerance.

## Phase 4: Multiome

MuData `atac` + `rna`; barcode intersection in `uns`; RNA taken from
CellRanger-ARC. **Gate:** loads in Muon; modality barcodes aligned.

## Phase 5: deeptools-core

In the deepTools repo, the `hp` crate is `cdylib` only and `covcalc.rs`
(~1900 lines) is tied to pyo3, so nothing outside it can depend on it.
1. Inventory what we need (public items seen so far): `covcalc::{Region, Bin,
   parse_regions, bam_pileup}`, `filtering::{Alignmentfilters, BlacklistIndex}`,
   `normalization`, `calc`, `filehandler` (BED/GTF/bigWig readers).
2. Split into an rlib `deeptools-core` with no pyo3; keep `hp` as a thin pyo3
   layer over it. This touches the deepTools repo: needs its own PR and review
   by its maintainers; existing tests (`src/tests`, `pydeeptools/.../test`)
   must pass unchanged.
3. Switch `scdeeptools-rs` to depend on `deeptools-core`.
**Gate:** deepTools test suite green; `scdeeptools-rs` builds against core.

## Phase 6: Alignment layer

Built on core (`Alignmentfilters`, `alignmentsieve.rs`, `covcalc`):
1. `scAlignmentSieve`: barcode-aware read/fragment filtering and Tn5 shift,
   based on `alignmentsieve.rs` (filters: mapq, flags, fragment length,
   blacklist, shift).
2. Rust `scSplit`: replaces the Python prototype if the Phase 1 timing shows
   it is too slow.
3. Per-cluster coverage tracks straight from fragments, via `covcalc`, so
   `scSplit` -> `bamCoverage` becomes one step.
**Gate:** outputs match the Phase 1 pipeline (`scSplit` + `bamCoverage`) on
one dataset.

## Cross-phase rules

- Docs and tests ship in the same commit as code (README docs policy).
- Anything unmeasured or unverified is marked as such in SPEC/PLAN until checked.
- Open decisions are listed in SPEC under the tool they affect.
