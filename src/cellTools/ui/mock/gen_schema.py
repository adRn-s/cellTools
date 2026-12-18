"""Regenerate fixtures/schema.json from the real backend (the mock must serve what the server serves).

    uv run --offline --extra ui --python 3.12 python src/cellTools/ui/mock/gen_schema.py
"""
import json
from pathlib import Path

from cellTools.ui.server.core import schema_info
from cellTools.workflow.state import Workflow

wf = Workflow()
out = {"info": schema_info(wf), "defaults": wf.to_dict(shared=True)}
path = Path(__file__).parent / "fixtures" / "schema.json"
path.write_text(json.dumps(out, indent=1, default=str) + "\n")
print(path, path.stat().st_size)
