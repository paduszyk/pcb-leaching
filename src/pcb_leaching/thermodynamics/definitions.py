"""Static validation of electroneutral salt and reaction definitions.

Balance checks only: no thermodynamic quantity is computed here, and a balanced definition is
not evidence of chemical applicability or computational compatibility.
"""

from __future__ import annotations

from pcb_leaching.chemistry import add_counts
from pcb_leaching.library.loader import Library
from pcb_leaching.library.validation import Issue


def salt_charge(lib: Library, components: dict[str, int]) -> int:
    return sum(lib.species[sid].charge * nu for sid, nu in components.items())


def validate_salts(lib: Library) -> list[Issue]:
    issues: list[Issue] = []
    add = issues.append
    covered: set[str] = set()
    for salt in lib.salts.values():
        sid = salt.salt_id
        missing = [c for c in salt.components if c not in lib.species]
        if missing:
            add(Issue("error", "salt.unknown_species", sid, f"unknown component(s) {missing}"))
            continue
        if any(nu <= 0 for nu in salt.components.values()):
            add(
                Issue(
                    "error", "salt.coefficient", sid, "stoichiometric coefficients must be positive"
                )
            )
        metal = lib.species.get(salt.metal_species)
        if metal is None or metal.metal is None or salt.metal_species not in salt.components:
            add(
                Issue(
                    "error",
                    "salt.metal_species",
                    sid,
                    "metal species missing or not a metal species",
                )
            )
            continue
        covered.add(metal.id)
        if salt.salt_id != f"salt_{metal.id}":
            add(Issue("error", "salt.id", sid, f"expected id salt_{metal.id}"))
        if metal.charge != salt.metal_species_charge:
            add(
                Issue(
                    "error",
                    "salt.metal_charge",
                    sid,
                    "recorded metal species charge differs from species",
                )
            )
        if salt_charge(lib, salt.components) != 0:
            add(
                Issue(
                    "error",
                    "salt.electroneutrality",
                    sid,
                    f"net charge {salt_charge(lib, salt.components)} != 0",
                )
            )
        n_metal = sum(
            lib.species[c].elements.get(metal.metal, 0) * nu for c, nu in salt.components.items()
        )
        if n_metal != 1:
            add(
                Issue(
                    "error", "salt.metal_atoms", sid, f"{n_metal} metal atoms; expected exactly 1"
                )
            )
        # Section 4.7 counterion convention: chloride for cations, choline for anions.
        counter = {c: nu for c, nu in salt.components.items() if c != metal.id}
        q = metal.charge
        expected = {"cl": q} if q > 0 else {"ch": -q} if q < 0 else {}
        if counter != expected:
            add(
                Issue(
                    "error",
                    "salt.counterion_rule",
                    sid,
                    f"counterions {counter} != convention {expected}",
                )
            )
        if salt.selection != metal.selection:
            add(
                Issue(
                    "error", "salt.selection", sid, "salt selection must follow its metal species"
                )
            )
    for sp in lib.species.values():
        if sp.metal is not None and sp.id not in covered:
            add(
                Issue(
                    "error",
                    "salt.missing",
                    sp.id,
                    "metal species has no electroneutral salt definition",
                )
            )
    return issues


def reaction_imbalance(lib: Library, signed: dict[str, int]) -> tuple[dict[str, int], int]:
    elements = add_counts(*((lib.species[s].elements, nu) for s, nu in signed.items()))
    charge = sum(lib.species[s].charge * nu for s, nu in signed.items())
    return elements, charge


def validate_reactions(lib: Library) -> list[Issue]:
    issues: list[Issue] = []
    add = issues.append
    for rx in lib.reactions.values():
        rid = rx.reaction_id
        ids = set(rx.reactants) | set(rx.products)
        missing = sorted(ids - set(lib.species))
        if missing:
            add(Issue("error", "reaction.unknown_species", rid, f"unknown species {missing}"))
            continue
        if any(n <= 0 for n in (*rx.reactants.values(), *rx.products.values())):
            add(
                Issue(
                    "error",
                    "reaction.coefficient",
                    rid,
                    "coefficients must be positive on each side",
                )
            )
        if set(rx.reactants) & set(rx.products):
            add(Issue("error", "reaction.both_sides", rid, "species appears on both sides"))
        elements, charge = reaction_imbalance(lib, rx.signed())
        if elements:
            add(Issue("error", "reaction.element_balance", rid, f"unbalanced elements {elements}"))
        if charge:
            add(Issue("error", "reaction.charge_balance", rid, f"net charge change {charge}"))
        if rx.role in ("core candidate", "core extension"):
            non_default = sorted(s for s in ids if lib.species[s].selection != "default")
            if non_default:
                add(
                    Issue(
                        "error",
                        "reaction.role",
                        rid,
                        f"core reaction uses non-default species {non_default}",
                    )
                )
    return issues
