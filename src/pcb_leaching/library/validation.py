"""Static chemical-definition validation (no quantum chemistry, no native execution).

These checks establish *definition* consistency only: explicit composition vs. identifier,
charge, electron-count parity, coordination numbers and collection rules. They say nothing
about protocol compatibility (spec Section 5.5) or physical validity of a model.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Literal

from pcb_leaching.chemistry import (
    add_counts,
    electron_count,
    element_table,
    hill_formula,
    multiplicity_parity_ok,
    parse_formula,
)
from pcb_leaching.library.loader import Library
from pcb_leaching.library.models import Species

Severity = Literal["error", "warning"]

ID_PATTERN = re.compile(r"^[a-z][a-z0-9_]*$")
METAL_KEY = re.compile(r"^([a-z]{2})(\d)$")
METAL_SYMBOLS = {
    "ag": "Ag",
    "cu": "Cu",
    "au": "Au",
    "ni": "Ni",
    "fe": "Fe",
    "sn": "Sn",
    "al": "Al",
    "pb": "Pb",
}
CHLORIDE, WATER = "cl", "wat"
CORE_COLLECTIONS = {
    frozenset({CHLORIDE}): "metal_chloride_complexes",
    frozenset({WATER}): "hydrated_metal_ions",
    frozenset({CHLORIDE, WATER}): "metal_chloride_water_complexes",
}
_SMILES_BRACKET = re.compile(r"\[([^\]]+)\]")
_SMILES_CHARGE = re.compile(r"([+-]+)(\d*)$")


@dataclass(frozen=True)
class Issue:
    severity: Severity
    code: str
    subject: str
    message: str

    def __str__(self) -> str:
        return f"[{self.severity}] {self.code} {self.subject}: {self.message}"


def smiles_formal_charge(smiles: str) -> int:
    """Sum of explicit bracket-atom charges in a SMILES string (no RDKit needed)."""
    total = 0
    for atom in _SMILES_BRACKET.findall(smiles):
        m = _SMILES_CHARGE.search(atom)
        if not m:
            continue
        signs, digits = m.groups()
        sign = 1 if signs[0] == "+" else -1
        total += sign * (int(digits) if digits else len(signs))
    return total


def parse_complex_id(species_id: str) -> tuple[str, int, list[tuple[str, int]]]:
    """Split ``cu2_1_cl_3_wat`` into (``cu``, 2, [(cl, 1), (wat, 3)])."""
    parts = species_id.split("_")
    m = METAL_KEY.match(parts[0])
    if not m or len(parts) % 2 != 1:
        raise ValueError(f"not a metal-species identifier: {species_id!r}")
    blocks = []
    for i in range(1, len(parts), 2):
        if not parts[i].isdigit():
            raise ValueError(f"expected ligand count at block {i // 2 + 1} of {species_id!r}")
        blocks.append((parts[i + 1], int(parts[i])))
    return m.group(1), int(m.group(2)), blocks


def _check_common(sp: Species, lib: Library, issues: list[Issue]) -> None:
    add = issues.append
    if not ID_PATTERN.match(sp.id):
        add(Issue("error", "id.format", sp.id, "identifier must be lowercase ASCII [a-z0-9_]"))
    coll = lib.collections.get(sp.collection)
    if coll is None:
        add(Issue("error", "collection.unknown", sp.id, f"unknown collection {sp.collection!r}"))
    else:
        if coll.default_role == "deferred":
            add(Issue("error", "collection.deferred", sp.id, f"{sp.collection} must remain empty"))
        expected = "default" if coll.default_enabled else "optional"
        if sp.selection != expected:
            add(
                Issue(
                    "error",
                    "selection.mismatch",
                    sp.id,
                    f"selection {sp.selection!r} inconsistent with collection {sp.collection!r}",
                )
            )
    table = element_table()
    unknown = sorted(set(sp.elements) - set(table))
    if unknown:
        add(Issue("error", "element.unknown", sp.id, f"no element data for {unknown}"))
        return
    if any(n <= 0 for n in sp.elements.values()):
        add(Issue("error", "element.count", sp.id, "element counts must be positive"))
    if hill_formula(sp.elements) != sp.formula:
        add(
            Issue(
                "error",
                "formula.mismatch",
                sp.id,
                f"formula {sp.formula!r} != Hill formula of elements {hill_formula(sp.elements)!r}",
            )
        )
    if not sp.multiplicities:
        add(Issue("error", "spin.missing", sp.id, "no candidate multiplicity"))
    n_el = electron_count(sp.elements, sp.charge)
    for mult in sp.multiplicities:
        if not multiplicity_parity_ok(n_el, mult):
            add(
                Issue(
                    "error",
                    "spin.parity",
                    sp.id,
                    f"multiplicity {mult} incompatible with {n_el} electrons (all-electron count)",
                )
            )
    if len(set(sp.multiplicities)) != len(sp.multiplicities):
        add(Issue("error", "spin.duplicate", sp.id, "duplicate multiplicity candidates"))
    if sp.smiles and smiles_formal_charge(sp.smiles) != sp.charge:
        add(
            Issue(
                "error",
                "smiles.charge",
                sp.id,
                f"SMILES charge {smiles_formal_charge(sp.smiles)} != charge {sp.charge}",
            )
        )


def _check_molecule(sp: Species, issues: list[Issue]) -> None:
    if sp.metal is not None or sp.ligands or sp.oxidation_state is not None:
        issues.append(
            Issue("error", "molecule.metal_fields", sp.id, "metal fields set on non-metal species")
        )
    if not sp.smiles:
        issues.append(
            Issue("error", "molecule.smiles", sp.id, "ordinary molecular species require SMILES")
        )
    if sp.formula_notation and parse_formula(sp.formula_notation) != sp.elements:
        issues.append(
            Issue("error", "formula.notation", sp.id, "formula notation disagrees with elements")
        )


def _check_metal(sp: Species, lib: Library, issues: list[Issue]) -> None:
    add = issues.append
    try:
        key, ox, blocks = parse_complex_id(sp.id)
    except ValueError as exc:
        add(Issue("error", "id.parse", sp.id, str(exc)))
        return
    symbol = METAL_SYMBOLS.get(key)
    if symbol is None or symbol != sp.metal:
        add(
            Issue(
                "error",
                "metal.mismatch",
                sp.id,
                f"identifier metal {key!r} vs metal column {sp.metal!r}",
            )
        )
        return
    if sp.oxidation_state != ox:
        add(
            Issue(
                "error",
                "oxidation.mismatch",
                sp.id,
                f"identifier {ox} vs column {sp.oxidation_state}",
            )
        )
    # Ligand blocks: known ligands, nonzero counts, canonical order chloride -> organic -> water.
    rank = {CHLORIDE: 0, WATER: 2}
    ranks = [rank.get(lid, 1) for lid, _ in blocks]
    if ranks != sorted(ranks) or len({lid for lid, _ in blocks}) != len(blocks):
        add(
            Issue(
                "error", "id.ligand_order", sp.id, "ligand blocks must be chloride, organic, water"
            )
        )
    if any(n <= 0 for _, n in blocks):
        add(Issue("error", "id.zero_count", sp.id, "zero ligand counts must be omitted"))
    if dict(blocks) != sp.ligands:
        add(
            Issue(
                "error",
                "ligands.mismatch",
                sp.id,
                f"identifier ligands {dict(blocks)} vs column {sp.ligands}",
            )
        )
    unknown = sorted(set(sp.ligands) - set(lib.ligands))
    if unknown:
        add(Issue("error", "ligand.unknown", sp.id, f"unknown ligand(s) {unknown}"))
        return
    lig = lib.ligands
    expected_elements = add_counts(
        ({symbol: 1}, 1), *((parse_formula(lig[lid].formula), n) for lid, n in sp.ligands.items())
    )
    if expected_elements != sp.elements:
        add(
            Issue(
                "error",
                "composition.mismatch",
                sp.id,
                f"elements {sp.elements} != metal + ligands {expected_elements}",
            )
        )
    expected_charge = ox + sum(lig[lid].charge * n for lid, n in sp.ligands.items())
    if expected_charge != sp.charge:
        add(
            Issue(
                "error",
                "charge.mismatch",
                sp.id,
                f"charge {sp.charge} != oxidation state + ligands {expected_charge}",
            )
        )
    expected_cn = sum(lig[lid].denticity * n for lid, n in sp.ligands.items())
    if sp.coordination_number != expected_cn:
        add(
            Issue(
                "error",
                "cn.mismatch",
                sp.id,
                f"coordination number {sp.coordination_number} != donor count {expected_cn}",
            )
        )
    if sp.kind == "monatomic_ion":
        if sp.ligands or sp.elements != {symbol: 1} or sp.charge != ox:
            add(
                Issue(
                    "error",
                    "bare.inconsistent",
                    sp.id,
                    "bare ion must be a single metal atom with charge = oxidation state",
                )
            )
        if sp.collection != "bare_metal_ions":
            add(Issue("error", "collection.mismatch", sp.id, "bare ion outside bare_metal_ions"))
        return
    if sp.kind != "metal_complex" or not sp.ligands:
        add(
            Issue(
                "error",
                "kind.mismatch",
                sp.id,
                "metal species with ligands must be kind metal_complex",
            )
        )
        return
    lids = frozenset(sp.ligands)
    if lids <= {CHLORIDE, WATER}:
        expected_coll = CORE_COLLECTIONS[lids]
    else:
        expected_coll = (
            "metal_chloride_hbd_complexes" if CHLORIDE in lids else "metal_hbd_complexes"
        )
    if sp.collection != expected_coll:
        add(Issue("error", "collection.mismatch", sp.id, f"expected collection {expected_coll!r}"))
    if not sp.starting_geometry:
        add(Issue("warning", "geometry.missing", sp.id, "no starting-geometry label"))
    if sp.coordination_number is not None and sp.coordination_number <= 1:
        add(
            Issue(
                "warning", "model.low_coordinate", sp.id, "one-coordinate model is diagnostic only"
            )
        )


def validate_species(lib: Library) -> list[Issue]:
    issues: list[Issue] = [Issue("error", "load.duplicate", "-", msg) for msg in lib.load_issues]
    for sp in lib.species.values():
        _check_common(sp, lib, issues)
        if sp.metal is None:
            _check_molecule(sp, issues)
        else:
            _check_metal(sp, lib, issues)
    for lig in lib.ligands.values():
        sp = lib.species.get(lig.species_id)
        if sp is None:
            issues.append(
                Issue("error", "ligand.species", lig.id, f"no species {lig.species_id!r}")
            )
        elif parse_formula(lig.formula) != sp.elements or lig.charge != sp.charge:
            issues.append(
                Issue(
                    "error",
                    "ligand.species_mismatch",
                    lig.id,
                    "ligand formula/charge differs from species",
                )
            )
    return issues
