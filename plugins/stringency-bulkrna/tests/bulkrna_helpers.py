"""In-memory GateContext builder for the bulk RNA predicates. They read `ctx.state.objects`,
`ctx.state.design`, `ctx.design`, `ctx.action`, `ctx.policy` and `ctx.project.profile`, so the
project config is a stand-in and the engine's own classes are used where they are cheap."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from stringency import hashing
from stringency.actions import Action
from stringency.config import Design, Objective
from stringency.policy import Policy, ProfilePolicy
from stringency.predicates.context import GateContext, ProjectConfig
from stringency.state import ObjectState, State

DESIGN: dict[str, Any] = {
    "design": 1,
    "library_type": "plasmidsaurus_3prime",
    "organism": "mouse",
    "units": {"observation": "sample", "sample": "sample", "animal": "animal"},
    "factors": {"genotype": {"column": "genotype", "levels": ["wt", "ko"]}},
    "batch": [],
    "replication_unit": "animal",
}

OBJECTIVE: dict[str, Any] = {
    "objective": 1,
    "id": "fixture",
    "question": "differential_expression",
    "contrasts": [["genotype", "ko", "wt"]],
    "replication_unit": "animal",
    "min_n_per_group": 3,
}


@dataclass(frozen=True)
class _Cfg:
    mode: str = "pipeline"
    profile: str = "standard"


def policy(ranges: dict[str, dict[str, list[float]]] | None = None) -> Policy:
    prof = {
        "strict": ProfilePolicy(remap={"flag": "block"}, params="locked", qc_ranges="strict"),
        "standard": ProfilePolicy(),
        "exploratory": ProfilePolicy(remap={"block": "flag"}, params="free", qc_ranges="wide"),
    }
    return Policy(version="test", profiles=prof, ranges=ranges or {})


def facts(**kv: Any) -> dict[str, ObjectState]:
    """One `analysis_summary` in the state, its facts as the extractor leaves them."""
    summary = {"extractor": "bulk.analysis_summary@1", "type": "analysis_summary", "domain": kv}
    digest = hashing.prefixed(hashing.hash_json(summary))
    return {"facts": ObjectState(type="analysis_summary", digest=digest, summary=summary)}


def ctx(
    operation: str,
    objects: dict[str, ObjectState] | None = None,
    *,
    phase: str = "pre",
    profile: str = "standard",
    ranges: dict[str, dict[str, list[float]]] | None = None,
    design: dict[str, Any] | None = None,
    **params: Any,
) -> GateContext:
    d = Design.model_validate({**DESIGN, **(design or {})})
    o = Objective.model_validate(OBJECTIVE)
    act = Action(
        action_id="A",
        run_id="RUN",
        step_id="01_step",
        attempt=1,
        operation=operation,
        module=f"{operation.replace('_', '-')}@0.1.0",
        parameters=dict(params),
        param_source={k: "default" for k in params},
        inputs={},
        input_digest="blake3:" + "00" * 32,
        params_hash="blake3:" + "00" * 32,
        proposed_by="pipeline",
        rationale_ref=None,
    )
    pc = ProjectConfig(
        config=_Cfg(profile=profile),  # type: ignore[arg-type]
        pipeline=None,  # type: ignore[arg-type]
        modules={},
        inputs=None,  # type: ignore[arg-type]
        object_types=("sample_table", "counts_matrix", "analysis_summary"),
    )
    state = State(
        run_id="RUN",
        after_step=None,
        objects=objects or {},
        design={**DESIGN, **(design or {})},
        objective=o.model_dump(),
        history=(),
        env={},
        mode="pipeline",
        profile=profile,
    )
    return GateContext(
        phase=phase,  # type: ignore[arg-type]
        project=pc,
        objective=o,
        design=d,
        state=state,
        action=act,
        history=(),
        output=None,
        policy=policy(ranges),
    )
