"""A modality profile: everything that differs between the RNA, ATAC and multiome workflows.

``Workflow`` (``state.py``) holds the logic every modality shares: locking, staleness, run hashes, the decision
log and the saved file. A ``Profile`` holds what is specific: the phases and their order, the dependency
graph between them, the parameter model of each phase, the tool and the store of each phase, and the
command builder. A new modality is a new profile module under ``cellTools.workflow.modalities`` that calls
``register``; nothing else needs to know its name. ``Workflow.modality`` selects the profile.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from cellTools.workflow.commands import Stage
    from cellTools.workflow.schema import _Model
    from cellTools.workflow.state import Workflow


@dataclass
class Profile:
    name: str
    label: str
    summary: str
    input_label: str                       # what ``settings.input`` is, for the landing screen
    input_suffixes: tuple[str, ...]        # accepted file names (lower case), for the file picker
    phases: tuple[str, ...]                # run order; a phase comes after everything it depends on
    phase_models: dict[str, type[_Model]]
    deps: dict[str, tuple[str, ...]]       # what each phase reads
    tools: dict[str, str]                  # CLI tool of each phase (none for a display-only phase)
    stores: dict[str, str]                 # file name (under the outdir) of each phase's output
    takes_seed: frozenset[str]             # tools that take --seed
    optional: tuple[str, ...]              # phases with an ``enabled`` switch; skipped phases pass their input on
    titles: dict[str, str]                 # screen title of each phase
    blurbs: dict[str, str]                 # one line under each phase's title
    views: frozenset[tuple[str, str]]      # (phase, name) plot data this modality serves; decisions are always served
    build: Callable[[Workflow, tuple[str, ...]], list[Stage]]
    build_explore: Callable[[Workflow, str], Stage]
    build_qc_view: Callable[[Workflow], list[Stage]] | None = None  # the QC screen's all-cells view, if it has one
    workflow: type[Workflow] = field(init=False)  # set by the modality module


PROFILES: dict[str, Profile] = {}


def register(profile: Profile, workflow: type[Workflow]) -> None:
    profile.workflow = workflow
    workflow.profile = profile
    PROFILES[profile.name] = profile


def get(name: str) -> Profile:
    import cellTools.workflow.modalities  # noqa: F401  (registers the profiles)

    try:
        return PROFILES[name]
    except KeyError:
        raise ValueError(f"unknown modality {name!r}; modalities are {', '.join(PROFILES)}") from None


def names() -> list[str]:
    import cellTools.workflow.modalities  # noqa: F401

    return list(PROFILES)
