"""Matched A/B/C composition variants and reference media (spec Section 6.3).

For one formulation, on a common basis of one mole ChCl and the formulation's own temperature:

* ``A`` dry: ChCl + acid at the reported molar ratio; crystal water excluded.
* ``B`` hydrated: the resolved wet formulation without H2O2 (same water per mole ChCl,
  crystal water included, same sodium/glycine/protonation scenario).
* ``C`` hydrated + H2O2: the resolved wet formulation itself.

B and C inherit the resolved formulation's status (``confirmed`` on the confirmed mass basis,
``provisional`` for an S03 acid/base hypothesis or on the old provisional basis). Where the
dry counterpart would not preserve the scenario chemistry (S03), A is blocked and only B/C
are compared. Variants are hypothetical compositions, not experimental conditions.
"""

from __future__ import annotations

from dataclasses import dataclass

from pcb_leaching.compositions.resolver import (
    CHCL,
    DEFAULT_BASIS,
    DRY_BASIS,
    PEROXIDE,
    WATER,
    CompositionResolver,
    ResolvedComposition,
)
from pcb_leaching.errors import CompositionError

VARIANTS = ("A_dry", "B_water", "C_water_h2o2")
MATCHED_BASIS = "per_mol_chcl_matched"


@dataclass(frozen=True)
class Medium:
    """A solvent medium for a native calculation: individual constituents and mole fractions."""

    medium_id: str
    temperature_k: float
    mole_fractions: dict[str, float]
    status: str  # reported | provisional | confirmed | blocked
    kind: str  # reference | formulation | variant
    formulation_id: str | None = None
    variant: str | None = None
    scenario: str | None = None
    blocked_reason: str | None = None
    assumptions: tuple[str, ...] = ()

    @property
    def usable(self) -> bool:
        return self.status != "blocked"


def _per_chcl(res: ResolvedComposition, cation: str) -> dict[str, float]:
    n = res.amounts_mol.get(cation)
    if not n:
        raise CompositionError(f"{res.formulation_id}: no {cation!r} to normalize on")
    return {s: a / n for s, a in res.amounts_mol.items()}


def _fractions(amounts: dict[str, float]) -> dict[str, float]:
    amounts = {s: a for s, a in amounts.items() if a > 0}
    total = sum(amounts.values())
    return {s: a / total for s, a in sorted(amounts.items())}


def _chcl_cation(resolver: CompositionResolver) -> str:
    species = resolver.catalog.reagents[CHCL].species or {}
    cations = [s for s in species if resolver.library.species[s].charge > 0]
    if len(cations) != 1:
        raise CompositionError("ChCl reagent must map to exactly one cation")
    return cations[0]


def matched_variants(
    resolver: CompositionResolver,
    formulation_id: str,
    *,
    scenario: str | None = None,
    basis: str = DEFAULT_BASIS,
) -> dict[str, Medium]:
    """The A/B/C media of one formulation (keys from ``VARIANTS``)."""
    cation = _chcl_cation(resolver)
    wet = resolver.resolve(formulation_id, scenario=scenario, basis=basis)
    t = wet.temperature_k
    out: dict[str, Medium] = {}

    dry = resolver.resolve(formulation_id, basis=DRY_BASIS)
    a_id = f"{formulation_id}.A_dry"
    if dry.status == "blocked":
        out["A_dry"] = Medium(
            a_id,
            t,
            {},
            "blocked",
            "variant",
            formulation_id,
            "A_dry",
            wet.scenario,
            dry.blocked_reason,
        )
    else:
        out["A_dry"] = Medium(
            a_id,
            t,
            _fractions(_per_chcl(dry, cation)),
            dry.status,
            "variant",
            formulation_id,
            "A_dry",
            None,
            None,
            tuple(dry.assumptions),
        )

    for key in ("B_water", "C_water_h2o2"):
        mid = f"{formulation_id}.{key}"
        if wet.status == "blocked":
            out[key] = Medium(
                mid,
                t,
                {},
                "blocked",
                "variant",
                formulation_id,
                key,
                wet.scenario,
                wet.blocked_reason,
            )
            continue
        amounts = _per_chcl(wet, cation)
        if key == "B_water":
            amounts.pop(PEROXIDE, None)
        if WATER not in amounts:
            raise CompositionError(f"{formulation_id}: resolved wet formulation has no water")
        out[key] = Medium(
            mid,
            t,
            _fractions(amounts),
            wet.status,
            "variant",
            formulation_id,
            key,
            wet.scenario,
            None,
            (*wet.assumptions, f"{MATCHED_BASIS}: amounts per mole {cation} of the wet recipe"),
        )
    return out


def water_reference(temperature_k: float) -> Medium:
    """Pure water at the given temperature: the default transfer reference (spec 6.3)."""
    return Medium(
        f"ref_water@{temperature_k:.2f}K",
        temperature_k,
        {WATER: 1.0},
        "reported",
        "reference",
    )
