# scdeeptools — Complete Execution Plan (post-review)

## Current State Summary

| Phase | Tool | Real Status | Plan Claims | Gap |
|-------|------|-------------|-------------|-----|
| 1 | `scSplit` | **DONE** — 11 tests pass incl. `--no-overwrite` and 1000 clusters at soft limit 256; 23 min BAM split verified | closed 2026-10-10 | None |
| 2 | `scCountMatrix` | **DONE** — Rust binary + wrapper, gates (a/b/c) vs pysam/ArchR; `--contigs` added; full 7 GB BAM gate: 18 s at `-p 128`, 2.2 GiB RSS, per-cell corr 0.9999998 vs 10x fragments; TSS `var` columns `gene_name`, `chrom`, `tss`, `strand` added with gate test; tiles peak RSS cut 3.03 GB -> 2.38 GB (full 462k-cell fragments, 500 bp tiles; var_names built after `set_x`, `per_contig` dropped after CSR build) | closed 2026-10-10 | None known |
| 3 | `scQC` | **DONE** — FRiP and TSS_enrichment follow SnapATAC2 v2.10.0 (insertion-based, `count` ignored, per-base TSS profile with 11 bp centre / (outer 100 bp + 0.1)); gate vs `snap.metrics.frip`/`tsse` on the chr21 slice (corr >= 0.99, median ratio 0.98-1.02) plus a brute-force reference test | closed 2026-10-13 | Not compared with ArchR [UNVERIFIED]; `n_fragments` counts rows |
| 4 | `scMuData` | **DONE (join + summary)** — inner/outer, `barcode_summary`, duplicate RNA var names made unique; synthetic + real PBMC gate (chr21 ATAC + full RNA) pass | closed 2026-10-13 | None known |
| 5 | `deeptools-core` | **NOT STARTED** | planned | — |
| 6 | Alignment layer | **NOT STARTED** | planned | — |

---

## Phase 1: `scSplit` — Production Hardening (minor)

### Findings
- [ ] **Lint/import hygiene**: `src/scdeeptools/scsplit.py` imports `pysam` only inside `_bam()` helper (should be top-level); add type hints.
- [ ] **Safety**: `outdir.mkdir(parents=True, exist_ok=True)` + `"wb"` opens overwrite silently. Add `--force` flag or fail if non-empty.
- [ ] **Docs**: `README.md` §Behaviour claims exact-string match but shows `AAAC-1` vs `AAAC` example; `_safe` ASCII rule now implemented but docstring still says "alphanumeric (including Unicode)" — contradicted.
- [ ] **Tests**: Add 1000-cluster gate test to CI (currently manual only).

### Remaining steps
1. Fix docstring/readme `_safe` description → ASCII-only.
2. Add `--force` / `--no-overwrite` CLI flag; update tests.
3. Run `uvx ruff check src tests` + `pytest -q tests/test_scsplit.py`.

### Verification
```bash
.venv/bin/pytest -q tests/test_scsplit.py && uvx ruff check src/scdeeptools/scsplit.py tests/test_scsplit.py
```

---

## Phase 2: `scCountMatrix` — Production Hardening

### Findings (real implementation, but gaps)
| File | Issue | Severity |
|------|-------|----------|
| `rust/src/count.rs:175` | Negative fragment end after offsets dropped silently; test only covers hand BAM | Medium |
| ~~`rust/src/main.rs`~~ | ~~`--contigs` flag missing; var axis = all chrom.sizes (6.1 M tiles)~~ — `--contigs` added; tiles memory reduced | done |
| ~~`rust/src/features.rs`~~ | ~~`--tss` var index = `gene_id` only~~ — `gene_name`, `chrom`, `tss`, `strand` now in `var` | done |
| `src/scdeeptools/sccountmatrix.py` | `shutil.which` + dev paths only; pip installers lack Cargo | High |
| `tests/` | No `--min-mapq`/`--drop-duplicates` gate on full dataset (only chr21) | Medium |

### Remaining steps (execution order)
1. **`rust/src/main.rs`**: Add `--contigs <comma,list>` flag; filter contigs before building var axis.
2. **`rust/src/features.rs`**: For `--tss`, add `gene_name`, `chrom`, `tss`, `strand` columns to var (store as strings).
3. **`rust/src/count.rs:175`**: Add warning to stderr when `end < start1` occurs (count dropped).
4. **`src/scdeeptools/sccountmatrix.py`**: Install-time binary discovery — if not found, raise `FileNotFoundError` with URL to prebuilt release (or instruct `pip install scdeeptools-rs` if published). For now, document in README.
5. **`tests/test_sccountmatrix_gate.py`**: Add full-BAM gate (release build, `-p 128`, `--min-mapq 30 --drop-duplicates`) with timing + RSS assertion.

### Verification per step
```bash
# 1-3
cargo build --release --manifest-path rust/Cargo.toml
.venv/bin/pytest -q tests/test_sccountmatrix_gate.py

# 4
# manual: pipx install . (or uv tool) from clean env; verify scCountMatrix runs

# 5
/usr/bin/time -v .venv/bin/scCountMatrix -i data/pbmc_granulocyte_sorted_3k/..._atac_possorted_bam.bam \
  -o /tmp/full_bam_gate.zarr --chrom-sizes data/reference/GRCh38.chrom.sizes \
  --drop-duplicates --min-mapq 30 -p 128
# check wall < 60s, RSS < 4 GiB, keys == chr21 reference * (cells_total/chr21_cells) ≈
```

---

## Phase 3: `scQC` — **FULL IMPLEMENTATION REQUIRED**

### Scope
Implement three metrics in `src/scdeeptools/qc_logic.py` against real PBMC 3k data:
- **TSS enrichment**: SnapATAC2 definition: per-base profile over TSS ±2000, 11 bp centre mean / (outer 100 bp mean + 0.1).
- **FRiP**: Tn5 insertions in peaks BED / total insertions; `count` column ignored (SnapATAC2 rule).
- **Fragment stats**: mean, median, nucleosome ratio (127–167 bp / <127 bp).

### Files to create/modify
1. **`src/scdeeptools/qc_logic.py`** — replace mock with real implementations:
   - `compute_tss_enrichment(fragments_tsv_gz, tss_bed, window=2000, flank=100) -> dict[str, float]`
   - `compute_frip(fragments_tsv_gz, peaks_bed) -> dict[str, float]`
   - `compute_fragment_stats(fragments_tsv_gz) -> dict[str, dict]`
2. **`src/scdeeptools/scqc.py`** — fix imports, call real logic, map to `adata.obs` by barcode.
3. **`docs/SPEC.md`** — replace placeholder table with exact formulas and references.
3. **`tests/test_scqc_gate.py`** — real gate using `data/pbmc_granulocyte_sorted_3k/`:
   - Load ATAC Zarr from Phase 2 output (or produce chr21 slice).
   - Run `scQC` with real fragments + GENCODE TSS + 10x peaks.
   - Assert per-cell corr >= 0.99 and median ratio in [0.98, 1.02] vs SnapATAC2 v2.10.0 (installed in `.venv`).

### Execution order
1. **Metric 1: Fragment stats** — simplest; iterate fragments once, per-barcode accumulators.
2. **Metric 2: FRiP** — read peaks BED into interval tree; iterate fragments, count overlaps.
3. **Metric 3: TSS enrichment** — read GTF, build TSS ± window per gene; count insertions in windows vs flanks per barcode.

### Verification per metric
```bash
# After each metric implementation
.venv/bin/pytest -q tests/test_scqc_gate.py -k "<metric>"
# Full gate
.venv/bin/scQC -i <zarr> -f data/pbmc_granulocyte_sorted_3k/..._atac_fragments.tsv.gz \
  -t data/reference/gencode.v32.annotation.gtf.gz -p data/pbmc_granulocyte_sorted_3k/peaks.bed
# Validate: .venv/bin/python -c "
import anndata; a=anndata.read_zarr('<zarr>'); print(a.obs[['TSS_enrichment','FRiP','n_fragments']].describe())
"
# Compare to SnapATAC2:
# snap.pp.import_data(...) + snap.pp.tss_enrichment(...) + snap.pp.frip(...)
```

### Edge cases / risks
- Barcodes in fragments ≠ barcodes in Zarr → map with `fillna(0.0)` (already in CLI).
- Large GTF → `pysam.TabixFile` on BGZIP GTF; fallback to `gzip.open` line scan.
- Memory: streaming per-contig fragments; avoid loading all into RAM.
- **Lint**: `uvx ruff check src/scdeeptools/qc_logic.py src/scdeeptools/scqc.py tests/test_scqc_gate.py` must pass.

---

## Phase 4: `scMuData` — **FULL IMPLEMENTATION REQUIRED**

### Scope
Consolidate ATAC (Zarr from `scCountMatrix`) + RNA (H5AD from CellRanger-ARC `filtered_feature_bc_matrix.h5`) into `.h5mu` with:
- Barcode intersection (inner join) or union (outer) configurable.
- Modality-specific obs/var preserved.
- Joint obs columns: `modality_atac`, `modality_rna`, `shared_barcode` bool.
- `uns` record of barcode counts per modality and overlap.

### Files to create/modify
1. **`src/scdeeptools/scmudata.py`** — full CLI:
   - `--atac <zarr> --rna <h5ad> --output <h5mu> [--join inner|outer]`
   - Load both, align on `obs_names`, construct `MuData`.
   - Write `uns['barcode_summary'] = {"atac_only": N, "rna_only": M, "both": K}`.
2. **`docs/SPEC.md`** — document MuData schema (modality names, obs/var conventions, uns keys).
3. **`tests/test_scmudata_gate.py`** — real gate:
   - Use `data/pbmc_granulocyte_sorted_3k/`:
     - ATAC: run `scCountMatrix` on full fragments (or existing Zarr if present).
     - RNA: `scanpy.read_10x_h5("filtered_feature_bc_matrix.h5")`.
   - Run `scMuData --join inner` → assert `mdata.mod['atac'].n_obs == mdata.mod['rna'].n_obs == 2711` (cell whitelist).
   - Run `--join outer` → assert `mdata.n_obs == 2711 + rna_only`.
   - Verify `uns['barcode_summary']` matches manual count.

### Execution order
1. Implement join logic with `anndata.concat(..., join="inner|outer")` or manual index alignment.
2. Add `uns` barcode summary.
3. Gate test on real data (may need to generate ATAC Zarr first if not cached).

### Verification
```bash
# Generate ATAC Zarr if needed (reuse Phase 2 gate output)
.venv/bin/scCountMatrix -i data/pbmc_granulocyte_sorted_3k/..._atac_fragments.tsv.gz \
  -o /tmp/atac_full.zarr --chrom-sizes data/reference/GRCh38.chrom.sizes --peaks data/.../peaks.bed -p 16

# RNA H5AD
.venv/bin/python -c "
import scanpy as sc; ad=sc.read_10x_h5('data/pbmc_granulocyte_sorted_3k/filtered_feature_bc_matrix.h5')
ad.write_h5ad('/tmp/rna.h5ad')
"

# Run scMuData
.venv/bin/scMuData -a /tmp/atac_full.zarr -r /tmp/rna.h5ad -o /tmp/pbmc.h5mu --join inner
# Validate
.venv/bin/python -c "
import mudata; m=mudata.read_h5mu('/tmp/pbmc.h5mu')
print(m.mod['atac'].n_obs, m.mod['rna'].n_obs, m.uns['barcode_summary'])
"
```

---

## Phase 5: `deeptools-core` Extraction (separate repo)

### Scope (unchanged from PLAN)
1. Inventory public API in deepTools `hp` crate: `covcalc`, `filtering`, `normalization`, `calc`, `filehandler`.
2. Split into `deeptools-core` rlib (no pyo3) + thin `hp` pyo3 layer.
3. PR to deepTools repo; all existing tests must pass.
4. Update `scdeeptools-rs` `Cargo.toml` to depend on `deeptools-core`.

### Risks
- DeepTools maintainers' review timeline (external).
- `covcalc.rs`, `filtering.rs`, `filehandler.rs`, `calc.rs`, `normalization.rs` have no pyo3 references (pyo3 appears only in `lib.rs` and the five command modules). Plan: `rlib` crate type, pyo3 and the command modules behind a `python` feature. [INFERENCE: not built or tried]
- **This phase can run in parallel after Phase 2 hardening.**

---

## Phase 6: Alignment Layer (depends on Phase 5)

### Scope (unchanged)
1. `scAlignmentSieve` — barcode-aware filter/shift using `Alignmentfilters`, `covcalc`.
2. Rust `scSplit` — replace Python prototype if Phase 1 timing justifies.
3. Per-cluster coverage from fragments via `covcalc`.

### Gate
- Outputs match Phase 1 pipeline (`scSplit` + `bamCoverage`) on PBMC 3k.

---

## Cross-Phase Rules (from PLAN, enforce now)

1. **No mock commits**: Every "closed" claim must have passing gate test on real data.
2. **Lint gate**: `uvx ruff check src tests` must be clean before any commit.
3. **Docs in same commit**: README + SPEC + PLAN updated with code.
4. **Mark unverified**: Any unmeasured claim in SPEC/PLAN tagged `[UNVERIFIED]`.

---

## Immediate Priority Order (next agent)

| Order | Task | Phase |
|-------|------|-------|
| 1 | ~~Revert/fix PLAN.md status~~ done | 3,4 |
| 2 | ~~`qc_logic.py` fragment stats / FRiP / TSS enrichment~~ implemented | 3 |
| 3 | ~~Wire `scQC` CLI + SPEC~~ done | 3 |
| 4 | ~~Validate FRiP + TSS_enrichment values vs SnapATAC2~~ done | 3 |
| 5 | ~~`scMuData` join + summary + real-data gate~~ done | 4 |
| 6 | ~~Phase 2: TSS `var` columns (gene_name, chrom, tss, strand)~~ done | 2 |
| 7 | `scCountMatrix`/`scQC`: GTF or BED for TSS (by extension); `--tss-feature gene\|transcript`. Default record type differs by tool (`scCountMatrix` = `gene`, `scQC` = `transcript`); pass the same `--tss-feature` to both to align them. Tested: BED == GTF matrix, scQC vs SnapATAC2 | 2, 3 |
| 8 | `scCountMatrix --standard snapatac2`: tiles follow `snap.pp.add_tile_matrix(paired-insertion)` (0-based tile index, one count per tile a fragment touches, `ceil(len/bin)` tiles, no size filter, excludes `chrM,chrY,M,Y`). Gate: entry-for-entry equal on the chr21 slice. Default stays `archr`. Peaks, TSS and gene matrices vs SnapATAC2 are not compared | 2 |

---

## Commands Reference (single source of truth)

```bash
# Lint + test (run after EVERY code change)
uvx ruff check src tests && .venv/bin/pytest -q

# Phase 3 metric development (iterative)
.venv/bin/pytest -q tests/test_scqc_gate.py -k "fragment|frip|tss"

# Phase 4 gate (after ATAC Zarr exists)
.venv/bin/scMuData -a <atac.zarr> -r <rna.h5ad> -o /tmp/out.h5mu --join inner
.venv/bin/python -c "import mudata; m=mudata.read_h5mu('/tmp/out.h5mu'); print(m.uns['barcode_summary'])"

# Phase 2 full-BAM timing (release build)
cargo build --release --manifest-path rust/Cargo.toml
/usr/bin/time -v .venv/bin/scCountMatrix -i <bam> -o /tmp/full.zarr --chrom-sizes <sizes> --drop-duplicates --min-mapq 30 -p 128

# Full suite
.venv/bin/pytest -q
```