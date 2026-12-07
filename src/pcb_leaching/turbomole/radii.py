"""Literature COSMO radii for metal ions (``definitions/metal_radii.yaml``).

Used by the sensitivity protocols (registry status ``sensitivity``) and by the production
protocol BP_TZVP_MR (status ``amended``, set ``kalvoda``). One radius per metal and
oxidation state: Shannon (1976) crystal radius for six-coordination x 2.00/0.88 x the set's
scale (Kalvoda et al. 2024 scheme), rounded half-up to 0.01 A; ions without a Shannon radius
use a fixed radius x scale, rounded half-up to 0.001 A. Non-metal radii are never changed.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import ROUND_HALF_UP, Decimal
from functools import lru_cache
from importlib import resources

import yaml
from pydantic import BaseModel, ConfigDict, ValidationError, model_validator

from pcb_leaching.errors import DefinitionError
from pcb_leaching.provenance import sha256_bytes

RADII_FILE = "metal_radii.yaml"


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class Scaling(_Strict):
    reference_ion: str
    reference_cr_a: float
    reference_radius_a: float


class RadiusSet(_Strict):
    scale: float
    description: str
    override: bool = True  # False: control set, vendor radii kept


class Ion(_Strict):
    element: str
    oxidation_state: int
    shannon_cr_a: float | None = None
    shannon_cn: int | None = None
    fixed_radius_a: float | None = None
    spin: str | None = None
    kalvoda_table_s2_a: float | None = None
    note: str = ""

    @model_validator(mode="after")
    def _one_source(self) -> Ion:
        if (self.shannon_cr_a is None) == (self.fixed_radius_a is None):
            raise ValueError(
                f"{self.element}{self.oxidation_state}+: give exactly one of shannon_cr_a "
                "and fixed_radius_a"
            )
        if self.shannon_cr_a is not None and self.shannon_cn is None:
            raise ValueError(f"{self.element}{self.oxidation_state}+: shannon_cn missing")
        return self


class CheckIon(_Strict):
    ion: str
    shannon_cr_a: float
    shannon_cn: int
    kalvoda_table_s2_a: float


class RadiiFile(_Strict):
    schema_: int
    checked_against_clean_copy: bool
    sources: dict[str, str]
    scaling: Scaling
    sets: dict[str, RadiusSet]
    ions: tuple[Ion, ...]
    reconstruction_check: tuple[CheckIon, ...] = ()

    model_config = ConfigDict(extra="forbid", frozen=True, populate_by_name=True)

    @model_validator(mode="after")
    def _unique(self) -> RadiiFile:
        keys = [(i.element, i.oxidation_state) for i in self.ions]
        dupes = sorted({k for k in keys if keys.count(k) > 1})
        if dupes:
            raise ValueError(f"duplicate ions: {dupes}")
        return self


def _half_up(value: Decimal, step: str) -> float:
    return float(value.quantize(Decimal(step), rounding=ROUND_HALF_UP))


@dataclass(frozen=True)
class MetalRadii:
    data: RadiiFile
    sha256: str

    @property
    def factor(self) -> Decimal:
        s = self.data.scaling
        return Decimal(str(s.reference_radius_a)) / Decimal(str(s.reference_cr_a))

    def from_cr(self, cr: float, scale: float = 1.0) -> float:
        return _half_up(Decimal(str(cr)) * self.factor * Decimal(str(scale)), "0.01")

    def ion(self, element: str, oxidation_state: int) -> Ion | None:
        for i in self.data.ions:
            if i.element == element and i.oxidation_state == oxidation_state:
                return i
        return None

    def radius(self, set_name: str, element: str, oxidation_state: int) -> float:
        try:
            rs = self.data.sets[set_name]
        except KeyError as exc:
            raise DefinitionError(f"unknown metal radius set {set_name!r}") from exc
        ion = self.ion(element, oxidation_state)
        if ion is None:
            raise DefinitionError(
                f"no {set_name} radius for {element}({oxidation_state:+d}) in {RADII_FILE}"
            )
        if ion.shannon_cr_a is not None:
            return self.from_cr(ion.shannon_cr_a, rs.scale)
        return _half_up(Decimal(str(ion.fixed_radius_a)) * Decimal(str(rs.scale)), "0.001")

    def unconfirmed_reason(self, element: str, oxidation_state: int) -> str | None:
        """Why a radius may not be used yet, or None.

        Shannon values were read from an OCR copy. An ion is confirmed when the file is marked
        as checked against a clean copy, or when Kalvoda et al. Table S2 lists the same ion (an
        independent source that the reconstruction reproduces). Fixed radii need no check.
        """
        ion = self.ion(element, oxidation_state)
        if ion is None or ion.shannon_cr_a is None or ion.kalvoda_table_s2_a is not None:
            return None
        if self.data.checked_against_clean_copy:
            return None
        return (
            f"{element}({oxidation_state:+d}): the Shannon radius in {RADII_FILE} is not yet "
            "checked against a clean copy of Shannon (1976) Table 1 "
            "(set checked_against_clean_copy: true after checking)"
        )

    def provenance(self, set_name: str) -> dict:
        return {
            "set": set_name,
            "scale": self.data.sets[set_name].scale,
            "file": RADII_FILE,
            "sha256": self.sha256,
            "checked_against_clean_copy": self.data.checked_against_clean_copy,
        }


def parse_radii(raw: bytes) -> MetalRadii:
    try:
        doc = yaml.safe_load(raw)
        doc["schema_"] = doc.pop("schema")
        data = RadiiFile.model_validate(doc)
    except (ValidationError, yaml.YAMLError, KeyError, TypeError) as exc:
        raise DefinitionError(f"Invalid metal radius file: {exc}") from exc
    return MetalRadii(data, sha256_bytes(raw))


@lru_cache(maxsize=1)
def load_metal_radii() -> MetalRadii:
    raw = resources.files("pcb_leaching.definitions").joinpath(RADII_FILE).read_bytes()
    return parse_radii(raw)
