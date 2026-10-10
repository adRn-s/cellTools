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
