"""Resolve reported formulations into individual-constituent amounts and mole fractions.

All results here are composition *hypotheses* derived from reported preparation descriptors
under an explicitly named mass basis. They are not measured or equilibrium speciation.
"""

from __future__ import annotations

import math
from importlib import resources
from importlib.resources.abc import Traversable
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, ValidationError

from pcb_leaching.chemistry import molar_mass
from pcb_leaching.errors import CompositionError, DefinitionError
from pcb_leaching.library.loader import Library

ResolutionStatus = Literal["reported", "provisional", "confirmed", "blocked"]
PROVISIONAL_BASIS = "provisional_total_mass_100g"  # pre-confirmation record (Milestones 1-2)
DEFAULT_BASIS = "total_mass_100g"  # user-confirmed wt% basis (2026-12-04)
# Worst status wins when a basis and a scenario hypothesis are combined.
_STATUS_ORDER = {"reported": 0, "confirmed": 1, "provisional": 2, "blocked": 3}
DRY_BASIS = "dry_reagents_per_mol_chcl"
WATER, PEROXIDE, CHCL = "wat", "h2o2", "chcl"
_MASS_TOL = 1e-9
_HYDRATE_WATER_TOL_PP = 0.005  # percentage points


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class MassBasis(_Strict):
    status: ResolutionStatus
    requires_explicit_opt_in: bool
    description: str


class Reagent(_Strict):
    name: str
    species: dict[str, int] | None = None
    species_by_representation: dict[str, dict[str, int]] | None = None


class Reported(_Strict):
    water_wt_percent: float = Field(ge=0)
    water_wt_percent_basis: str | None = None
    water_wt_percent_including_hydrate: float | None = None
    h2o2_wt_percent: float = Field(ge=0)
    additives_wt_percent: dict[str, float] = Field(default_factory=dict)
    temperature_k: float = Field(gt=0)
    duration_h: float | None = None


class Neutralization(_Strict):
    base: str
    acid: str
    conjugate_base: str
    water: str


class Scenario(_Strict):
    status: ResolutionStatus
    glycine_representation: Literal["neutral", "zwitterion"] | None = None
    neutralization: Neutralization | None = None
    reason: str


class Formulation(_Strict):
    description: str
    hba_hbd_molar_ratio: dict[str, float]
    reported: Reported
    default_scenario: str | None = None
    scenarios: dict[str, Scenario] = Field(default_factory=dict)
    notes: list[str] = Field(default_factory=list)


class FormulationCatalog(_Strict):
    schema_version: Literal[1]
    mass_bases: dict[str, MassBasis]
    reagents: dict[str, Reagent]
    formulations: dict[str, Formulation]


class ResolvedComposition(BaseModel):
    formulation_id: str
    scenario: str | None
    basis: str
    status: ResolutionStatus
    temperature_k: float
    amounts_mol: dict[str, float] = Field(default_factory=dict)
    mole_fractions: dict[str, float] = Field(default_factory=dict)
    total_mass_g: float | None = None
    net_charge_mol: float | None = None
    implied_total_water_wt_percent: float | None = None
    assumptions: list[str] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)
    blocked_reason: str | None = None


def load_catalog(path: Path | Traversable | None = None) -> FormulationCatalog:
    entry = path or resources.files("pcb_leaching.definitions").joinpath("formulations.yaml")
    try:
        data = yaml.safe_load(entry.read_text(encoding="utf-8"))
        return FormulationCatalog.model_validate(data)
    except (yaml.YAMLError, ValidationError) as exc:
        raise DefinitionError(f"Invalid formulation catalog: {exc}") from exc


class CompositionResolver:
    def __init__(self, catalog: FormulationCatalog, library: Library):
        self.catalog = catalog
        self.library = library
        self._check_references()

    # -- helpers -------------------------------------------------------------------------
    def _check_references(self) -> None:
        for rid, reagent in self.catalog.reagents.items():
            maps = [reagent.species] if reagent.species else []
            maps += list((reagent.species_by_representation or {}).values())
            if not maps:
                raise DefinitionError(f"Reagent {rid!r} maps to no species")
            for mapping in maps:
                for sid in mapping:
                    if sid not in self.library.species:
                        raise DefinitionError(f"Reagent {rid!r} references unknown species {sid!r}")
        for fid, f in self.catalog.formulations.items():
            for rid in [*f.hba_hbd_molar_ratio, *f.reported.additives_wt_percent]:
                if rid not in self.catalog.reagents:
                    raise DefinitionError(f"{fid}: unknown reagent {rid!r}")
            if f.hba_hbd_molar_ratio.get(CHCL) != 1:
                raise DefinitionError(f"{fid}: molar ratio must be normalized to chcl = 1")
            if f.default_scenario and f.default_scenario not in f.scenarios:
                raise DefinitionError(f"{fid}: unknown default scenario {f.default_scenario!r}")

    def species_mass(self, sid: str) -> float:
        return molar_mass(self.library.species[sid].elements)

    def _reagent_species(self, rid: str, representation: str | None) -> dict[str, int]:
        reagent = self.catalog.reagents[rid]
        if reagent.species is not None:
            return reagent.species
        assert reagent.species_by_representation is not None
        if representation is None:
            raise CompositionError(f"Reagent {rid!r} needs an explicit representation choice")
        try:
            return reagent.species_by_representation[representation]
        except KeyError as exc:
            raise CompositionError(
                f"Reagent {rid!r} has no representation {representation!r}"
            ) from exc

    def reagent_mass(self, rid: str, representation: str | None = None) -> float:
        reagent = self.catalog.reagents[rid]
        mapping = reagent.species or next(iter((reagent.species_by_representation or {}).values()))
        if representation is not None:
            mapping = self._reagent_species(rid, representation)
        return sum(self.species_mass(s) * n for s, n in mapping.items())

    def _finish(self, res: ResolvedComposition, amounts: dict[str, float]) -> ResolvedComposition:
        amounts = {s: n for s, n in amounts.items() if n != 0.0}
        if any(n < 0 for n in amounts.values()):
            raise CompositionError(f"{res.formulation_id}: negative amount in {amounts}")
        total = sum(amounts.values())
        if not total > 0:
            raise CompositionError(f"{res.formulation_id}: non-positive total amount")
        res.amounts_mol = amounts
        res.mole_fractions = {s: n / total for s, n in amounts.items()}
        res.total_mass_g = sum(self.species_mass(s) * n for s, n in amounts.items())
        res.net_charge_mol = sum(self.library.species[s].charge * n for s, n in amounts.items())
        if abs(res.net_charge_mol) > 1e-12 * total:
            raise CompositionError(
                f"{res.formulation_id}: composition not electroneutral ({res.net_charge_mol})"
            )
        if not math.isclose(sum(res.mole_fractions.values()), 1.0, rel_tol=1e-12):
            raise CompositionError(f"{res.formulation_id}: mole fractions do not sum to one")
        if WATER in amounts:
            res.implied_total_water_wt_percent = (
                100 * amounts[WATER] * self.species_mass(WATER) / res.total_mass_g
            )
        return res

    # -- public API ------------------------------------------------------------------------
    def resolve(
        self, formulation_id: str, *, scenario: str | None = None, basis: str = DEFAULT_BASIS
    ) -> ResolvedComposition:
        try:
            f = self.catalog.formulations[formulation_id]
        except KeyError as exc:
            raise CompositionError(f"Unknown formulation {formulation_id!r}") from exc
        if basis == DRY_BASIS:
            return self._resolve_dry(formulation_id, f)
        if basis not in self.catalog.mass_bases:
            raise CompositionError(f"Unknown mass basis {basis!r}")
        mb = self.catalog.mass_bases[basis]
        rep = f.reported
        res = ResolvedComposition(
            formulation_id=formulation_id,
            scenario=None,
            basis=basis,
            status=mb.status,
            temperature_k=rep.temperature_k,
        )
        res.assumptions.append(mb.description.strip())
        res.assumptions.extend(f.notes)

        sc: Scenario | None = None
        if f.scenarios:
            name = scenario or f.default_scenario
            if name is None:
                res.status = "blocked"
                res.blocked_reason = (
                    f"No composition hypothesis selected; choose one of: {', '.join(f.scenarios)}"
                )
                return res
            if name not in f.scenarios:
                raise CompositionError(f"{formulation_id}: unknown scenario {name!r}")
            sc = f.scenarios[name]
            res.scenario = name
            res.assumptions.append(sc.reason.strip())
            # A selected acid/base hypothesis is still a hypothesis: a confirmed mass basis
            # does not make it confirmed.
            if _STATUS_ORDER[sc.status] > _STATUS_ORDER[res.status]:
                res.status = sc.status
        elif scenario is not None:
            raise CompositionError(f"{formulation_id} defines no scenarios")

        dry_mass = (
            100.0
            - rep.water_wt_percent
            - rep.h2o2_wt_percent
            - sum(rep.additives_wt_percent.values())
        )
        if dry_mass <= 0:
            raise CompositionError(f"{formulation_id}: non-positive dry reagent mass {dry_mass}")
        unit_mass = sum(c * self.reagent_mass(r) for r, c in f.hba_hbd_molar_ratio.items())
        r_chcl = dry_mass / unit_mass
        representation = sc.glycine_representation if sc else None

        amounts: dict[str, float] = {}

        def add(rid: str, n_units: float) -> None:
            for sid, k in self._reagent_species(rid, representation).items():
                amounts[sid] = amounts.get(sid, 0.0) + k * n_units

        for rid, coef in f.hba_hbd_molar_ratio.items():
            add(rid, coef * r_chcl)
        add("water", rep.water_wt_percent / self.species_mass(WATER))
        add("hydrogen_peroxide", rep.h2o2_wt_percent / self.species_mass(PEROXIDE))
        for rid, wt in rep.additives_wt_percent.items():
            add(rid, wt / self.reagent_mass(rid, representation))

        if sc is not None and sc.neutralization is not None:
            nz = sc.neutralization
            b = amounts.get(nz.base, 0.0)
            if not 0 < b < amounts.get(nz.acid, 0.0):
                raise CompositionError(f"{formulation_id}: neutralization requires 0 < base < acid")
            amounts[nz.acid] -= b
            amounts[nz.conjugate_base] = amounts.get(nz.conjugate_base, 0.0) + b
            amounts[nz.water] = amounts.get(nz.water, 0.0) + b
            amounts[nz.base] = 0.0
        if sc is not None and sc.status == "blocked":
            res.status = "blocked"
            res.blocked_reason = sc.reason.strip()

        self._finish(res, amounts)
        if res.total_mass_g is not None and abs(res.total_mass_g - 100.0) > _MASS_TOL * 100:
            raise CompositionError(
                f"{formulation_id}: mass balance {res.total_mass_g:.12g} g != 100 g"
            )
        reported_total = rep.water_wt_percent_including_hydrate
        if reported_total is not None and res.implied_total_water_wt_percent is not None:
            delta = res.implied_total_water_wt_percent - reported_total
            if abs(delta) > _HYDRATE_WATER_TOL_PP:
                res.warnings.append(
                    f"Implied total water {res.implied_total_water_wt_percent:.2f} wt% differs "
                    f"from reported {reported_total:.2f} wt% by {delta:+.3f} percentage points; "
                    "recipe not adjusted, "
                    "user-confirmed basis required."
                )
        return res

    def _resolve_dry(self, formulation_id: str, f: Formulation) -> ResolvedComposition:
        """Dry HBA:HBD counterfactual per mole ChCl; crystal water excluded."""
        res = ResolvedComposition(
            formulation_id=formulation_id,
            scenario=None,
            basis=DRY_BASIS,
            status="reported",
            temperature_k=f.reported.temperature_k,
        )
        if f.reported.additives_wt_percent or f.scenarios:
            res.status = "blocked"
            res.blocked_reason = (
                "Dry counterpart not defined: additives/acid-base scenario chemistry "
                "would not be preserved"
            )
            return res
        res.assumptions.append(
            "Hypothetical dry ChCl + acid at the reported molar ratio; crystal water excluded."
        )
        amounts: dict[str, float] = {}
        for rid, coef in f.hba_hbd_molar_ratio.items():
            for sid, k in self._reagent_species(rid, None).items():
                if sid == WATER:
                    continue
                amounts[sid] = amounts.get(sid, 0.0) + k * coef
        return self._finish(res, amounts)
