"""Typed records for species, collections, ligands, salts and reactions."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

Selection = Literal["default", "optional", "deferred"]
SpeciesKind = Literal["molecule", "monatomic_ion", "metal_complex"]
CollectionRole = Literal["required", "reference", "core", "optional", "deferred"]


class _Frozen(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")


class Collection(_Frozen):
    id: str
    default_role: CollectionRole
    default_enabled: bool
    description: str


class Ligand(_Frozen):
    id: str
    species_id: str
    name: str
    formula: str
    charge: int
    denticity: int = Field(ge=1)
    donor_atoms: str
    binding_note: str = ""


class Species(_Frozen):
    """A fixed elemental composition, formal charge and intended coordination environment.

    Composition is stored explicitly; the identifier is only cross-checked against it.
    """

    id: str
    name: str = ""
    collection: str
    selection: Selection
    kind: SpeciesKind
    metal: str | None = None
    oxidation_state: int | None = None
    charge: int
    formula: str
    formula_notation: str
    elements: dict[str, int]
    ligands: dict[str, int] = Field(default_factory=dict)
    coordination_number: int | None = None
    multiplicities: tuple[int, ...]
    nominal_configuration: str = ""
    starting_geometry: str = ""
    smiles: str = ""
    usage: str = ""
    model_flags: tuple[str, ...] = ()

    @property
    def is_metal_species(self) -> bool:
        return self.metal is not None


class Salt(_Frozen):
    salt_id: str
    metal_species: str
    components: dict[str, int]
    metal_species_charge: int
    selection: Selection


class Reaction(_Frozen):
    reaction_id: str
    reactants: dict[str, int]
    products: dict[str, int]
    role: str
    execution: Literal["opt-in"]
    # "spec": normative inventory (spec 9.8.1, reactions.csv); "extension": user-defined
    # reactions (spec 9.8 allows them), kept in reactions_extensions.csv.
    source: Literal["spec", "extension"] = "spec"

    def signed(self) -> dict[str, int]:
        """Signed stoichiometry: reactants negative, products positive."""
        result: dict[str, int] = {}
        for sid, n in self.reactants.items():
            result[sid] = result.get(sid, 0) - n
        for sid, n in self.products.items():
            result[sid] = result.get(sid, 0) + n
        return result
