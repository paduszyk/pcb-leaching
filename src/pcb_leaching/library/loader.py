"""Load curated definition tables into typed records."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from importlib import resources
from importlib.resources.abc import Traversable
from pathlib import Path

from pydantic import ValidationError

from pcb_leaching.chemistry import parse_counts
from pcb_leaching.errors import DefinitionError
from pcb_leaching.library.models import Collection, Ligand, Reaction, Salt, Species


@dataclass(frozen=True)
class Library:
    collections: dict[str, Collection]
    ligands: dict[str, Ligand]
    species: dict[str, Species]
    salts: dict[str, Salt]
    reactions: dict[str, Reaction]
    load_issues: tuple[str, ...] = field(default=())

    def in_collection(self, collection: str) -> list[Species]:
        return [s for s in self.species.values() if s.collection == collection]

    def metal_species(self, *, include_optional: bool = False) -> list[Species]:
        return [
            s
            for s in self.species.values()
            if s.is_metal_species and (include_optional or s.selection == "default")
        ]


def builtin_root() -> Traversable:
    return resources.files("pcb_leaching.definitions")


# User-defined reactions (Milestone 5). Optional in a custom definitions root; a reaction ID
# that also appears in reactions.csv is reported as a duplicate.
EXTENSION_REACTIONS = "reactions_extensions.csv"


def _rows(root: Traversable | Path, name: str) -> list[dict[str, str]]:
    entry = root.joinpath(name)
    if not entry.is_file():
        raise DefinitionError(f"Definition file missing: {name}")
    text = entry.read_text(encoding="utf-8")
    reader = csv.DictReader(text.splitlines())
    rows = list(reader)
    if reader.fieldnames is None:
        raise DefinitionError(f"Definition file has no header: {name}")
    return rows


def _opt_int(value: str) -> int | None:
    value = value.strip()
    return int(value) if value else None


def _species(row: dict[str, str]) -> Species:
    return Species(
        id=row["id"],
        name=row["name"],
        collection=row["collection"],
        selection=row["selection"],
        kind=row["kind"],
        metal=row["metal"] or None,
        oxidation_state=_opt_int(row["oxidation_state"]),
        charge=int(row["charge"]),
        formula=row["formula"],
        formula_notation=row["formula_notation"],
        elements=parse_counts(row["elements"]),
        ligands=parse_counts(row["ligands"]),
        coordination_number=_opt_int(row["coordination_number"]),
        multiplicities=tuple(int(m) for m in row["multiplicities"].split(";") if m.strip()),
        nominal_configuration=row["nominal_configuration"],
        starting_geometry=row["starting_geometry"],
        smiles=row["smiles"],
        usage=row["usage"],
        model_flags=tuple(f for f in row["model_flags"].split(";") if f),
    )


def _index(records, key: str, kind: str, issues: list[str]) -> dict:
    result = {}
    for rec in records:
        k = getattr(rec, key)
        if k in result:
            issues.append(f"duplicate {kind} id {k!r}")
            continue
        result[k] = rec
    return result


def load_library(root: Traversable | Path | None = None) -> Library:
    """Load all definition tables. Parse errors raise; duplicates are reported as issues."""
    root = builtin_root() if root is None else root
    issues: list[str] = []
    try:
        collections = [
            Collection(
                id=r["id"],
                default_role=r["default_role"],
                default_enabled=r["default_enabled"].strip().lower() == "true",
                description=r["description"],
            )
            for r in _rows(root, "collections.csv")
        ]
        ligands = [
            Ligand(**{**r, "charge": int(r["charge"]), "denticity": int(r["denticity"])})
            for r in _rows(root, "ligands.csv")
        ]
        species = [_species(r) for r in _rows(root, "species.csv")]
        salts = [
            Salt(
                salt_id=r["salt_id"],
                metal_species=r["metal_species"],
                components=parse_counts(r["components"]),
                metal_species_charge=int(r["metal_species_charge"]),
                selection=r["selection"],
            )
            for r in _rows(root, "salts.csv")
        ]
        reactions = [
            Reaction(
                reaction_id=r["reaction_id"],
                reactants=parse_counts(r["reactants"]),
                products=parse_counts(r["products"]),
                role=r["role"],
                execution=r["execution"],
                source=source,
            )
            for name, source in (
                ("reactions.csv", "spec"),
                (EXTENSION_REACTIONS, "extension"),
            )
            if source == "spec" or root.joinpath(name).is_file()
            for r in _rows(root, name)
        ]
    except (ValidationError, KeyError, ValueError) as exc:
        raise DefinitionError(f"Cannot parse definitions: {exc}") from exc
    return Library(
        collections=_index(collections, "id", "collection", issues),
        ligands=_index(ligands, "id", "ligand", issues),
        species=_index(species, "id", "species", issues),
        salts=_index(salts, "salt_id", "salt", issues),
        reactions=_index(reactions, "reaction_id", "reaction", issues),
        load_issues=tuple(issues),
    )
