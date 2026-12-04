"""COSMOtherm native protocol registry (spec Sections 5.5.2 and 8.2).

The registry is read from ``definitions/cosmotherm_protocols.yaml``. It records what the
installed 2026 manual says, with page references, and whether a native run has confirmed it.
The input builder takes its keyword whitelist from here.
"""

from __future__ import annotations

from dataclasses import dataclass
from importlib import resources
from importlib.resources.abc import Traversable
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, ValidationError

from pcb_leaching.errors import DefinitionError
from pcb_leaching.provenance import sha256_bytes

Status = Literal["manual", "native_verified", "untested", "not_planned"]


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class Manual(_Strict):
    title: str
    file: str
    pages: int


class Syntax(_Strict):
    status: Status
    facts: list[str]


class Keywords(_Strict):
    global_: list[str] = Field(alias="global")
    compound: list[str]
    mixture: list[str]


class Convention(_Strict):
    status: Status
    pages: list[int]
    statement: str
    consequence: str | None = None


class Mode(_Strict):
    status: Status
    manual_section: str | None = None
    template: str | None = None
    output: str | None = None
    reference_state: str | None = None
    native_check: Status | None = None


class ErrorCodes(_Strict):
    persistent: dict[int, str]
    setup: dict[int, str]
    license: dict[int, str]


class Cosmobase(_Strict):
    directories: dict[str, str]
    references: dict[str, str]


class NativeFixture(_Strict):
    id: str
    path: str
    date: str
    program: str
    level: str
    confirms: list[str]
    observations: list[str] = Field(default_factory=list)


class WarningRule(_Strict):
    id: str
    pattern: str
    effect: str
    qualification: Literal["harmless", "decision_required", "error"]


class BenchmarkTolerances(_Strict):
    decided: str
    mu_abs_kj_mol: float
    area_rel: float
    volume_rel: float
    sigma_profile_l1_rel_area: float
    # Largest difference of matching interatomic distances (angstrom) for which the project
    # and COSMObase geometries count as the same structure. Pairs above it are scientific
    # sensitivity comparisons (spec 5.5.4), not protocol-equivalence benchmarks.
    geometry_max_dev_a: float = 0.01


class RegistryFile(_Strict):
    schema_version: Literal[1]
    manual: Manual
    syntax: Syntax
    keywords: Keywords
    conventions: dict[str, Convention]
    modes: dict[str, Mode]
    error_codes: ErrorCodes
    cosmobase: Cosmobase
    benchmark_tolerances: BenchmarkTolerances | None = None
    warnings: list[WarningRule] = Field(default_factory=list)
    native_fixtures: list[NativeFixture] = Field(default_factory=list)


@dataclass(frozen=True)
class CosmothermRegistry:
    data: RegistryFile
    sha256: str

    def allowed(self, area: Literal["global", "compound", "mixture"]) -> frozenset[str]:
        kw = self.data.keywords
        names = {"global": kw.global_, "compound": kw.compound, "mixture": kw.mixture}[area]
        return frozenset(n.lower() for n in names)

    def error_category(self, code: int) -> str:
        codes = self.data.error_codes
        if code in codes.license:
            return "license"
        if code in codes.setup:
            return "setup"
        if code in codes.persistent:
            return "persistent"
        return "unknown_error"

    def error_text(self, code: int) -> str | None:
        codes = self.data.error_codes
        for table in (codes.persistent, codes.setup, codes.license):
            if code in table:
                return table[code]
        return None


def classify_message(registry: CosmothermRegistry, line: str) -> WarningRule | None:
    import re

    for rule in registry.data.warnings:
        if re.search(rule.pattern, line, re.I):
            return rule
    return None


def load_cosmotherm_registry(path: Path | Traversable | None = None) -> CosmothermRegistry:
    entry = path or resources.files("pcb_leaching.definitions").joinpath(
        "cosmotherm_protocols.yaml"
    )
    raw = entry.read_bytes()
    try:
        data = RegistryFile.model_validate(yaml.safe_load(raw.decode("utf-8")))
    except (yaml.YAMLError, ValidationError) as exc:
        raise DefinitionError(f"Invalid COSMOtherm protocol registry: {exc}") from exc
    return CosmothermRegistry(data=data, sha256=sha256_bytes(raw))
