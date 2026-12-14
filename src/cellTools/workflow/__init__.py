"""Shared workflow model for the RNA QC/analysis explorer: schema, state, command builder.

Depends only on pydantic and pyyaml (``pip install cellTools[workflow]``), so the CLI docs,
the web UI and an MCP server can all import it.
"""
from cellTools.workflow.commands import PendingFlagError, Stage, build, build_explore, script
from cellTools.workflow.schema import PHASES, field_meta
from cellTools.workflow.state import InputMismatchError, PhaseLockedError, Workflow

__all__ = ["PHASES", "InputMismatchError", "PendingFlagError", "PhaseLockedError", "Stage", "Workflow", "build", "build_explore",
           "field_meta", "script"]
