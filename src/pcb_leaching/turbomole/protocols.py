"""Typed access to the TURBOMOLE protocol registry (``definitions/turbomole_protocols.yaml``)."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from importlib import resources
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, ValidationError, model_validator

from pcb_leaching.errors import DefinitionError
from pcb_leaching.provenance import sha256_bytes

REGISTRY_FILE = "turbomole_protocols.yaml"


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class EvidenceSource(_Strict):
    description: str
    sha256: str | None = None


class ScfRescue(_Strict):
    scfdamp: str
    scforbitalshift: str
    scfiterlimit: int


class Common(_Strict):
    functional: str
    gridsize: str
    dispersion: Literal["none"]
    ri: bool
    symmetry: Literal["c1"]
    scfconv: int
    scfdamp: str
    scforbitalshift: str
    scfdiis: bool
    lastdiag: bool
    cosmo_rsolv: str
    cosmo_refind: str
    epsilon: Literal["infinity"]
    operating_system: str
    scf_rescue: tuple[ScfRescue, ...] = ()


class Stage(_Strict):
    shared_with: str | None = None
    evidence: str | None = None
    requires: str | None = None
    method: Literal["dft", "turpac"] = "dft"
    turpac: tuple[str, ...] = ()
    basis: str | None = None
    jbas: str | None = None
    ecp: str | None = None
    cosmo_variant: Literal["klamt", "isorad"] | None = None
    use_contcav: bool = False
    isorad: bool = False
    weight_derivatives: bool = False
    ricore: int | None = None
    scfiterlimit: int | None = None
    maxcor_mib: int | None = None
    geometry: Literal["optimize", "single_point"] | None = None
    jobex_arguments: tuple[str, ...] = ()
    cosmo_out: str | None = None
    require_fine_cavity: bool = False
    # Sensitivity protocols (metal-radius extension): the geometry is the published final
    # coordinate file of another level's library entry, and metal COSMO radii come from a set
    # in definitions/metal_radii.yaml (one radius per metal and oxidation state).
    geometry_from_level: str | None = None
    radius_set: str | None = None
    deviations: tuple[str, ...] = ()

    @model_validator(mode="after")
    def _complete(self) -> Stage:
        if self.shared_with is None:
            missing = [
                k
                for k in ("evidence", "basis", "jbas", "ecp", "geometry")
                if getattr(self, k) is None
            ]
            if missing:
                raise ValueError(f"stage lacks {missing}")
            if self.geometry == "optimize" and not self.jobex_arguments:
                raise ValueError("optimization stage needs jobex_arguments")
            if self.geometry_from_level and self.requires:
                raise ValueError("geometry_from_level and requires are exclusive")
        return self


class Protocol(_Strict):
    ctd: str
    # sensitivity: a documented deviation from the vendor protocol (spec 5.5 exception, user
    # decision 2026-12-05). Its files go to their own library level, are never qualified for
    # production and may be used only by qualification (diagnostic) COSMOtherm runs.
    # amended: a production protocol that deviates from the vendor protocol by a documented,
    # user-approved amendment to spec 5.5 (production metal radii, user decision 2026-12-07).
    status: Literal["native_evidence", "blocked", "sensitivity", "amended"]
    opt_in: bool
    description: str
    final_stage: str
    stages: dict[str, Stage]
    blocked_reasons: tuple[str, ...] = ()
    sensitivity_notes: tuple[str, ...] = ()
    amendment_notes: tuple[str, ...] = ()

    @model_validator(mode="after")
    def _final(self) -> Protocol:
        if self.final_stage not in self.stages:
            raise ValueError(f"final_stage {self.final_stage!r} not among stages")
        if self.status == "blocked" and not self.blocked_reasons:
            raise ValueError("a blocked protocol must give reasons")
        if self.status == "sensitivity":
            if not self.opt_in or not self.sensitivity_notes:
                raise ValueError("a sensitivity protocol must be opt-in and give notes")
            if not any(st.radius_set for st in self.stages.values()):
                raise ValueError("a sensitivity protocol must name a radius_set")
        if self.status == "amended":
            if not self.amendment_notes:
                raise ValueError("an amended protocol must give amendment notes")
            if not any(st.radius_set for st in self.stages.values()):
                raise ValueError("an amended protocol must name a radius_set")
        return self


class Registry(_Strict):
    schema_: int = Field(alias="schema")
    evidence_sources: dict[str, EvidenceSource]
    common: Common
    protocols: dict[str, Protocol]


@dataclass(frozen=True)
class ResolvedStage:
    """A concrete stage: its canonical owner (protocol, stage id) and settings."""

    protocol: str
    stage_id: str
    spec: Stage

    @property
    def key(self) -> str:
        return f"{self.protocol}.{self.stage_id}"


@dataclass(frozen=True)
class LoadedRegistry:
    registry: Registry
    sha256: str

    def protocol(self, level: str) -> Protocol:
        try:
            return self.registry.protocols[level]
        except KeyError as exc:
            raise DefinitionError(f"No TURBOMOLE protocol for level {level!r}") from exc

    def resolve(self, level: str, stage_id: str) -> ResolvedStage:
        stage = self.protocol(level).stages[stage_id]
        if stage.shared_with:
            owner, _, sid = stage.shared_with.partition(".")
            return self.resolve(owner, sid)
        return ResolvedStage(level, stage_id, stage)

    def chain(self, level: str) -> list[ResolvedStage]:
        """Stages needed for the final COSMO file of ``level``, dependencies first."""
        proto = self.protocol(level)
        order: list[str] = []

        def visit(sid: str, depth: int = 0) -> None:
            if depth > len(proto.stages):
                raise DefinitionError(f"cyclic stage dependencies in {level}")
            req = proto.stages[sid].requires
            if req:
                visit(req, depth + 1)
            if sid not in order:
                order.append(sid)

        visit(proto.final_stage)
        return [self.resolve(level, sid) for sid in order]


@lru_cache(maxsize=1)
def load_registry() -> LoadedRegistry:
    raw = resources.files("pcb_leaching.definitions").joinpath(REGISTRY_FILE).read_bytes()
    try:
        reg = Registry.model_validate(yaml.safe_load(raw))
    except (ValidationError, yaml.YAMLError) as exc:
        raise DefinitionError(f"Invalid TURBOMOLE protocol registry: {exc}") from exc
    for pid, proto in reg.protocols.items():
        for sid, st in proto.stages.items():
            if st.shared_with:
                owner, _, other = st.shared_with.partition(".")
                if owner not in reg.protocols or other not in reg.protocols[owner].stages:
                    raise DefinitionError(f"{pid}.{sid}: unknown shared stage {st.shared_with}")
            if st.evidence:
                src = st.evidence.split("#", 1)[0]
                if src not in reg.evidence_sources:
                    raise DefinitionError(f"{pid}.{sid}: unknown evidence source {src!r}")
            if st.geometry_from_level:
                base = reg.protocols.get(st.geometry_from_level)
                if base is None or base.status not in ("native_evidence", "amended"):
                    raise DefinitionError(
                        f"{pid}.{sid}: geometry_from_level {st.geometry_from_level!r} is not a "
                        "native_evidence or amended protocol"
                    )
            if st.radius_set:
                from pcb_leaching.turbomole.radii import load_metal_radii

                if st.radius_set not in load_metal_radii().data.sets:
                    raise DefinitionError(f"{pid}.{sid}: unknown radius_set {st.radius_set!r}")
    return LoadedRegistry(reg, sha256_bytes(raw))
