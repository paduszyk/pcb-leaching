"""Solvation contributions of balanced exchange reactions (spec 9.8, Milestone 5).

For a balanced reaction with signed coefficients nu_i and a medium M at temperature T:

* ``delta_r_solv`` = sum_i nu_i [Mu_i(M) - Mu_i(water, T)]: the change of the reaction's
  solvation contribution on going from pure water to M. Mu is COSMOtherm's pseudo-chemical
  potential (mu - RT ln x) at each medium's actual composition. The reaction is charge
  balanced, so single-ion convention terms cancel.
* ``ligand_term`` = RT sum_j nu_j ln x_j(M) over the non-metal species (free chloride, free
  water), defined only where all of them are present (x > 0) in M. The metal species stay at
  infinite dilution; their concentration ratio is the unknown speciation and is never computed.
* ``delta_r_solv_plus_ligands`` = delta_r_solv + ligand_term. Differences of this column
  between two media at the same temperature and level give the medium-to-medium shift of the
  reaction's Gibbs energy at fixed metal-species ratio (the water reference cancels).

None of these is a reaction Gibbs energy or an equilibrium constant: the solvent-independent
gas-phase and reference terms are absent and not needed for these differences. Only exchange
reactions are evaluated (user decision 2026-12-04); formation reactions from bare ions are not.
Results are valid for the same metal only (scope ``same_metal_reaction``).
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from pcb_leaching.library.loader import Library

R_KJ_PER_MOL_K = 8.314462618e-3
SCOPE = "same_metal_reaction"
REFERENCE_PREFIX = "ref_water@"


def _f(x) -> float:
    return float(x)


def evaluated_reactions(lib: Library) -> list[str]:
    """Reaction IDs evaluated here: exchange reactions only (spec and extension)."""
    return sorted(rid for rid in lib.reactions if rid.startswith("exchange_"))


def reaction_solvation(mu_rows: Iterable[dict], lib: Library) -> list[dict]:
    """One row per (level, exchange reaction, medium) from extracted chemical potentials.

    ``mu_rows`` are rows of ``chemical_potentials.csv`` (strings or numbers). Only affinity
    jobs on project files are used, as for the transfer tables.
    """
    by_medium: dict[tuple[str, str], dict[str, dict]] = {}
    refs: dict[tuple[str, float], str] = {}
    for r in mu_rows:
        if r["job_kind"] != "affinity" or r["file_origin"] != "project":
            continue
        level, medium = r["level"], r["medium_id"]
        by_medium.setdefault((level, medium), {})[r["species_id"]] = r
        if medium.startswith(REFERENCE_PREFIX):
            refs[(level, round(_f(r["temperature_k"]), 2))] = medium
    out: list[dict] = []
    for rid in evaluated_reactions(lib):
        rx = lib.reactions[rid]
        signed = rx.signed()
        metal_ids = [s for s in signed if lib.species[s].metal]
        reference_form = next(s for s in metal_ids if signed[s] < 0)
        product_form = next(s for s in metal_ids if signed[s] > 0)
        for (level, medium), species in sorted(by_medium.items()):
            if medium.startswith(REFERENCE_PREFIX):
                continue
            any_row = next(iter(species.values()))
            temp = _f(any_row["temperature_k"])
            ref_id = refs.get((level, round(temp, 2)))
            ref = by_medium.get((level, ref_id), {}) if ref_id else {}
            row = {
                "level": level,
                "reaction_id": rid,
                "source": rx.source,
                "metal": reference_form.split("_")[0],
                "reference_form": reference_form,
                "product_form": product_form,
                "product_charge": lib.species[product_form].charge,
                "medium_id": medium,
                "medium_status": any_row["medium_status"],
                "temperature_k": temp,
                "reference_medium_id": ref_id,
                "delta_r_solv_kj_mol": None,
                "ligand_term_kj_mol": None,
                "delta_r_solv_plus_ligands_kj_mol": None,
                "status": "computed",
                "validity_scope": None,
                "scope": None,
                "note": "",
                "source_jobs": "",
            }
            missing = sorted(s for s in signed if s not in species or s not in ref)
            if ref_id is None:
                row["status"] = "not computable: no pure-water reference at this temperature"
                out.append(row)
                continue
            if missing:
                row["status"] = f"not computable: missing {', '.join(missing)}"
                out.append(row)
                continue
            rows = [species[s] for s in signed] + [ref[s] for s in signed]
            row["delta_r_solv_kj_mol"] = sum(
                nu * (_f(species[s]["value"]) - _f(ref[s]["value"])) for s, nu in signed.items()
            )
            ligands = {s: nu for s, nu in signed.items() if not lib.species[s].metal}
            absent = sorted(s for s in ligands if _f(species[s]["mole_fraction"]) <= 0)
            if absent:
                row["note"] = (
                    f"ligand term not defined: {', '.join(absent)} absent from the medium"
                )
            else:
                rt = R_KJ_PER_MOL_K * temp
                row["ligand_term_kj_mol"] = rt * sum(
                    nu * math.log(_f(species[s]["mole_fraction"])) for s, nu in ligands.items()
                )
                row["delta_r_solv_plus_ligands_kj_mol"] = (
                    row["delta_r_solv_kj_mol"] + row["ligand_term_kj_mol"]
                )
            scopes = {r.get("scope") for r in rows}
            row["scope"] = "diagnostic" if "diagnostic" in scopes else "production"
            ok = all(r.get("validity_scope") in ("full", "relative_same_species") for r in rows)
            row["validity_scope"] = SCOPE if ok else "unverified"
            row["source_jobs"] = ";".join(sorted({r["job_id"] for r in rows}))
            out.append(row)
    return out


def summary(rows: list[dict]) -> dict:
    computed = [r for r in rows if r["status"] == "computed"]
    return {
        "reactions_evaluated": len({r["reaction_id"] for r in rows}),
        "reactions_computed": len({r["reaction_id"] for r in computed}),
        "rows_computed": len(computed),
        "rows_not_computable": len(rows) - len(computed),
        "not_computable": sorted(
            {f"{r['reaction_id']}: {r['status']}" for r in rows if r["status"] != "computed"}
        ),
        "scope": SCOPE,
    }
