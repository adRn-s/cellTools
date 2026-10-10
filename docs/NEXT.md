# Handoff notes (scratch, delete when phase 2 closes)

2026-10-10, written mid-phase 2 so work can resume after context loss.

- Latest commit at time of writing: `0cbc9e3` (scCountMatrix tiles, gate b passed, 8 tests).
- Subagent `PeaksTss` is implementing `--peaks` / `--tss` in `rust/`, `tests/`, `docs/`, README. Not committed. Parent commits after its report.
- DECISION (user, 2026-10-10): libclang is installed on this host; switch the Rust stack to `rust-htslib`
  (probe build of rust-htslib 1.0.1 in /tmp/probe succeeded with no workaround). Do it AFTER PeaksTss finishes:
  1. `rust/src/count.rs` tabix query + `main.rs` index read (`noodles_tabix::fs::read`, `noodles_csi::BinningIndex`) -> `rust_htslib::tbx`.
  2. Remove `noodles-*` from `rust/Cargo.toml`. Gate tests (`tests/test_sccountmatrix_gate.py`) must pass unchanged; counts identical.
  3. Fix docs that give "avoids libclang" as the reason for noodles (PLAN.md phase 2 step 3, DATA.md).
  4. Verify deepTools builds without the `LIBCLANG_PATH`/`BINDGEN_EXTRA_CLANG_ARGS` workaround, then delete that section from DATA.md and `.venv-dt` workaround notes.
- Still open in phase 2: BAM path (rust-htslib, `CB` tag, ArchR offsets +4/-5), SnapATAC2 read check, gate (c) timing on the full 467 MB fragments file, Python wrapper entry point.

## Update (PeaksTss finished, verified by parent)
- `--peaks` / `--tss` implemented by subagent: `rust/src/features.rs` new; `scan_fragments` in `count.rs` is the tabix swap point for rust-htslib.
- ArchR facts it found: peak logic is in `R/MatrixFeatures.R` (no `MatrixPeaks.R`); overlap closed/inclusive; every overlapping peak +1; strand ignored; `ceiling=4` of addPeakMatrix NOT applied (deviation, documented).
- TSS: var index = gene_id only (anndata 0.7 needs polars frame for extra var columns). Window is a plain +-flank, ArchR gene-score model not compared.
- Subagent debug-build chr21 timings (-p 4): tiles 18.8 s, peaks 2.1 s, tss 12.1 s.
- NEXT for parent: (1) commit this, (2) switch reader to rust-htslib per list above, (3) BAM path, (4) SnapATAC2 check, (5) full-data timing (release build), (6) python wrapper.

## rust-htslib switch: in progress (parent, 2026-10-10)
- Commit `0929732` = PeaksTss done. Working tree: `rust/Cargo.toml` has `rust-htslib = { version = "1.0.1", default-features = false }` added (noodles-* still present, to be removed).
- Edit plan: in `rust/src/count.rs` `scan_fragments` (line ~45; params `frags: &Path`, `index: &noodles_tabix::Index`, plus contig/len/params/whitelist/sink) replace the noodles `Builder...build_from_path / Region / reader.query` block with `rust_htslib::tbx::{Reader, Read}`:
  `let mut r = Reader::from_path(frags)?; let tid = r.tid(contig)?; r.fetch(tid, 0, u32::MAX as u64)?; for rec in r.records() { let rec = rec?; /* Vec<u8> line */ }`.
  `Reader::from_path` finds `<file>.tbi` itself; `r.seqnames()` gives index contigs (replaces `noodles_csi::BinningIndex` in `main.rs` ~line 140-147 `in_index`). Drop the `index` parameter from `scan_fragments`, `count_tiles`, `count_features` and the 2 call sites in `main.rs` (~line 164, 167). tbx `Reader` is `Send` but not `Sync`: create one per contig inside the rayon closure (already so).
- Then: remove `noodles-tabix/-csi/-core` from Cargo.toml; `cargo build` (needs libclang on this host: installed by root); `.venv/bin/pytest -q` must give 16 passed, counts unchanged.
- Then docs: PLAN.md (reader choice, the "avoids libclang" wording), DATA.md (remove deepTools libclang workaround only after verifying `../deepTools` builds without it: `uv pip install ../deepTools` into a fresh venv with SETUPTOOLS_SCM_PRETEND_VERSION=0.0.1), README if it mentions noodles.

## rust-htslib switch: exact edit state (parent, mid-edit)
Tools note: `read` of relative paths fails here; use absolute `/scratch/local/nano/home/bioinfo/scdeeptools/...`. Tags change after every edit; re-read.
- `rust/src/main.rs` (tag was #4249): lines 140-147 = `let mut tbi...; let index = noodles_tabix::fs::read(&tbi)...; let in_index: HashSet<String> = { use noodles_csi::BinningIndex; ... };`
  -> replace with `let in_index: HashSet<String> = rust_htslib::tbx::Reader::from_path(&a.input).with_context(..)?.seqnames().into_iter().collect();`
  (needs `use rust_htslib::tbx::Read;`). Call sites: line 164 `count_tiles(&a.input, &index, name, *len, *tile, &p, whitelist.as_ref())`, line 167 `count_features(&a.input, &index, name, *len, &p, whitelist.as_ref(), &fs.per_contig[i])` -> delete the `&index,` argument in both.
- `rust/src/count.rs` (tag #EAE5): `scan_fragments` is around lines 42-117 with the noodles `Builder::default().set_index(index.clone()).build_from_path(..)`, `Region::new(contig, ..)`, `reader.query(&region)?`, `rec.as_ref()` line &str; `count_tiles`/`count_features` ~118-176 take `index: &noodles_tabix::Index`. Remove that param everywhere, imports at top (`use noodles_core::Region; use noodles_tabix::io::indexed_reader::Builder;`).
- After edits: delete the 3 noodles deps from `rust/Cargo.toml`, `cargo build`, `.venv/bin/pytest -q` => 16 passed.
