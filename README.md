# scdeeptools

deepTools-style utilities for single-cell data. scATAC first, multiome later.
Native format: AnnData (Zarr), MuData for multiome. Exports `.h5ad`.

Docs: [`docs/SPEC.md`](docs/SPEC.md) (what), [`docs/PLAN.md`](docs/PLAN.md) (phases and gates), [`docs/DESIGN.md`](docs/DESIGN.md) (why), [`docs/DATA.md`](docs/DATA.md) (test data).

## Tools

| Tool | Status |
|---|---|
| `scSplit` | BAM (`CB` tag) or 10x `fragments.tsv.gz` -> one file per cluster. Output feeds `bamCoverage` / `computeMatrix` / `plotHeatmap`. |
| `scCountMatrix` | planned (Rust, `anndata-zarr`): cells x bins/peaks/TSS |
| `scQC` | planned: TSS enrichment, FRiP, fragment sizes -> `obs` |

## scSplit

Why: deepTools assumes one BAM per sample. `scSplit` makes one file per cluster
(pseudobulk) so `bamCoverage`, `computeMatrix` and `plotHeatmap` work unchanged.

```
scSplit -i fragments.tsv.gz -c clusters.tsv -o out/
scSplit -i possorted.bam   -c clusters.tsv -o out/ [--tag CB]
```

Input and output:

| | BAM | Fragments |
|---|---|---|
| Input | any BAM with a barcode tag; streamed once, no index needed | bgzip + tabix (`-p bed`), barcode in column 4 |
| Output | `<cluster>.bam` + `.bai` | `<cluster>.fragments.tsv.gz` + `.tbi` |
| Order | input order kept; outputs are indexed, so input must be coordinate-sorted | input order kept |
| Content | header and reads copied unchanged | lines copied verbatim, extra columns kept |

`clusters.tsv`: `barcode<TAB>cluster`, no header; blank and `#` lines skipped.

Behaviour to know:

- Barcodes not in `clusters.tsv` are dropped. BAM reads without the tag are dropped. No warning.
- Barcodes match as exact strings. `AAAC-1` does not match `AAAC`; normalise first.
- A barcode listed twice keeps its last cluster.
- Cluster labels become file names (`[A-Za-z0-9._-]` kept, rest `_`). Labels that
  collide after this (`a/b`, `a_b`) are an error.
- All clusters are written in one pass, so one file handle per cluster stays open.
  Hundreds of clusters can hit `ulimit -n`.
- Per-cluster record counts go to stderr. Exit code is non-zero only if nothing matched.

Code: `src/scdeeptools/scsplit.py`; module docstring lists the same rules.
Tests: `tests/test_scsplit.py`.

## Docs policy

Every tool ships with: module docstring (why + behaviour + limits), function
docstrings (contract), a README section, and tests for each documented rule.
Change behaviour -> change the docs in the same commit. Design decisions go in
`docs/DESIGN.md`.

## Dev

```
uv venv && SETUPTOOLS_SCM_PRETEND_VERSION=0.0.1 uv pip install -e '.[test]'
.venv/bin/pytest
```
