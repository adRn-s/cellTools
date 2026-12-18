"""Shared workflow model for the cellStudio explorer: schema, state, command builder, one profile per modality.

Depends only on pydantic and pyyaml (``pip install cellTools[workflow]``), so the CLI docs,
the web UI and an MCP server can all import it.
"""
from cellTools.workflow.commands import PendingFlagError, Stage, build, build_explore, script
from cellTools.workflow.profile import Profile
from cellTools.workflow.profile import get as get_profile
from cellTools.workflow.profile import names as modality_names
from cellTools.workflow.schema import field_meta
from cellTools.workflow.state import InputMismatchError, PhaseLockedError, Workflow

__all__ = ["InputMismatchError", "PendingFlagError", "PhaseLockedError", "Profile", "Stage", "Workflow", "build",
           "build_explore", "field_meta", "get_profile", "modality_names", "script"]
