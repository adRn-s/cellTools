"""Regenerate fixtures/schema.json from the real workflow models (needs pydantic and pyyaml).

    uv run --python 3.12 --with pydantic --with pyyaml --with-editable . \
        python src/cellTools/ui/mock/gen_schema.py
"""
import json
from pathlib import Path

from cellTools.workflow.schema import PHASES, STATUS_LABELS
from cellTools.workflow.state import Workflow

schema = Workflow.model_json_schema()
# The QC gates stop being pending when work package 1 (feat/qc-gates) lands; the mock assumes it has.
for name in ("max_genes", "min_counts", "max_counts", "min_complexity", "min_pct_mt"):
    schema["$defs"]["QC"]["properties"][name]["pending"] = False
out = {"schema": schema, "phases": list(PHASES), "status_labels": STATUS_LABELS}
wf = Workflow().to_dict(shared=True)
out["defaults"] = wf
path = Path(__file__).parent / "fixtures" / "schema.json"
path.write_text(json.dumps(out, indent=1) + "\n")
print(path, path.stat().st_size)
