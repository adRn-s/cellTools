# AGENTS.md

Overrides the top-level `bioinfo/AGENTS.md` for this repo only (private, greenfield).

- Commit and push straight to `master`. No PRs, no release-please message, no per-push confirmation. This changes when the repo goes public or gets collaborators; the PR rule then applies again.
- Conventional commits still apply.
- Subagents work in their own git worktree (`wt switch --create <branch> --no-cd -y`, or `git worktree add`), not in the master checkout. Merge their branch into `master` when done.
- Production-server rules from the top-level file are unchanged.
