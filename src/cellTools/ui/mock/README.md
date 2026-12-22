# cellStudio mock API

A stdlib-only (Python 3.9+) stand-in for the backend API (`src/cellTools/ui/server/`), to build and test the frontend before the real server exists.

    PYTHONPATH=src python -m cellTools.ui.mock                    # http://127.0.0.1:8765/
    python -m cellTools.ui.mock --preset all                      # every phase already run
    python -m cellTools.ui.mock --cells 100000 --speed 5          # 100k cells, faster fake jobs

Presets: `fresh` (nothing run, the first-step card shows), `qc` (fingerprinted and QC run), `all`
(every phase run; qc and features locked). Open the printed URL; `#qc`, `#features`, `#doublets`,
`#graph`, `#umap`, `#cluster`, `#input` select a screen.

What is real: the QC metrics of the 11769 cells of the 10x PBMC 10k v3 sample (`fixtures/qc_cells.tsv.gz`,
from `cellQC-rna-rs --mt-prefix MT-` on `data/pbmc_rna10k/`), the gates (a QC run recomputes `pass_qc` and the MAD `auto`
bounds), the lock / reopen / stale / run-needed rules (same as `cellTools.workflow.state`), the
parameter schema (`fixtures/schema.json`, from `gen_schema.py`), the columns binary format, the SSE
events. What is made up: scree, doublet scores and histogram, the sweep table, the UMAP layout,
every decisions.json except QC. No tool runs; a "run" streams about 15 fake log lines.

Tests: `pytest src/cellTools/ui/mock/tests/test_mock.py`; `node --test src/cellTools/ui/mock/tests/unit.mjs`;
end to end in headless chromium (`CHROME=...` to choose the binary):
`python -m cellTools.ui.mock --port 8777 --speed 20 & node src/cellTools/ui/mock/tests/e2e.mjs http://127.0.0.1:8777 [shots-dir]`.

## Same shapes as the real server

The mock answers with the shapes of `cellTools.ui.server` (workflow state with nested `parameters`,
`tool_decisions`, `warnings`, `running_job`; job info; decisions.json; scree rows; sweep rows).
`tests/test_shapes.py` starts both on local ports, drives them with the same calls and compares every
JSON body by key structure; with `CELLSTUDIO_TEST_H5` and `CELLTOOLS_BIN_DIR` set it also runs the
real chain (fingerprint, QC, features, graph, umap, cluster, explore, doublets):

    uv run --offline --extra ui --extra umap --with pytest pytest src/cellTools/ui/mock/tests/test_shapes.py

`tests/e2e_real.mjs` drives the browser through the same chain on the real server. Regenerate
`fixtures/schema.json` with `gen_schema.py` when the schema changes.
