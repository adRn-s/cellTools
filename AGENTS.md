# AGENTS.md

Overrides the top-level `bioinfo/AGENTS.md` for this repo only (private, greenfield).

- Commit and push straight to `master`. No PRs, no release-please message, no per-push confirmation. This changes when the repo goes public or gets collaborators; the PR rule then applies again.
- Conventional commits still apply.
- Subagents work in their own git worktree (`wt switch --create <branch> --no-cd -y`, or `git worktree add`), not in the master checkout. Merge their branch into `master` when done.
- Production-server rules from the top-level file are unchanged.

## Sandbox (nono): where agents can write

- Writable: the repo and every checkout under `$HOME/bioinfo`, `$TMPDIR` (= `$HOME/.cache/nono-tmp`, on `/scratch`, 4+ TB free), `/tmp`, `/dev/shm`, the session scratchpad. Read-only: `$HOME/orca/workspaces/*` (Orca worktrees), `$HOME/.cache` (rest), `$HOME/.config`. Check a path first: `nono why --self --path <p> --op write`.
- Big outputs and scratch builds go to `$TMPDIR/<task>/`, not into a checkout: `CARGO_TARGET_DIR=$TMPDIR/cargo-target-<task> cargo build --release --manifest-path rust/Cargo.toml`, then `--bin-dir`/`CELLTOOLS_BIN_DIR` = `$CARGO_TARGET_DIR/release`. Benchmark workdirs: `python docs/benchmarks/<script>.py $TMPDIR/<task> ...`. Delete them when done; keep only the result `.md`/`.tsv` in the repo.
- In an Orca worktree under `$HOME/orca/workspaces`, `rust/target` and `data/` writes are denied: set `CARGO_TARGET_DIR` as above. `/tmp` is shared between agents; use a unique `<task>` name.
- Datasets: `$HOME/bioinfo/scdeeptools/data/` (master checkout, read it from any worktree; inventory in `data/README.md`). Never write into it from a benchmark: copy the store to the workdir first.
- Do not edit the nono profiles (`~/.config/nono`); ask the user for a profile change.
