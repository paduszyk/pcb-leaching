"""Exchange-reaction solvation contributions (Milestone 5, spec 9.8)."""

from __future__ import annotations

import math

import pytest

from pcb_leaching.cosmotherm.report import _reaction_section
from pcb_leaching.thermodynamics.reactions import (
    R_KJ_PER_MOL_K,
    SCOPE,
    evaluated_reactions,
    reaction_solvation,
    summary,
)

M, W, T = "s01_oxa.reported", "ref_water@353.15K", 353.15

# Hand-picked numbers (kJ/mol) and mole fractions for cu2_6_wat + 4 cl -> cu2_4_cl + 6 wat.
MEDIUM = {"cu2_6_wat": (19.0, 0.0), "cl": (9.0, 0.08), "cu2_4_cl": (-5.0, 0.0), "wat": (21.0, 0.7)}
WATER = {"cu2_6_wat": (38.0, 0.0), "cl": (-1.0, 0.0), "cu2_4_cl": (-10.0, 0.0), "wat": (22.0, 1.0)}


def _row(medium, sid, value, x, scope="production", validity="full"):
    metal = sid.startswith("cu")
    return {
        "job_kind": "affinity",
        "file_origin": "project",
        "job_id": f"BP_TZVP.affinity.{medium}",
        "level": "BP_TZVP",
        "medium_id": medium,
        "medium_status": "confirmed",
        "temperature_k": str(T),
        "species_id": sid,
        "value": str(value),
        "mole_fraction": str(x),
        "scope": scope,
        "validity_scope": "relative_same_species" if metal else validity,
    }


def _rows(medium=MEDIUM, **kw):
    return [_row(M, s, v, x, **kw) for s, (v, x) in medium.items()] + [
        _row(W, s, v, x) for s, (v, x) in WATER.items()
    ]


def _one(rows, rid="exchange_cu2_4_cl"):
    (r,) = [r for r in rows if r["reaction_id"] == rid and r["medium_id"] == M]
    return r


def test_exchange_solvation_matches_hand_calculation(lib):
    r = _one(reaction_solvation(_rows(), lib))
    expected = (-5 - -10) + 6 * (21 - 22) - (19 - 38) - 4 * (9 - -1)  # = -22
    assert r["status"] == "computed"
    assert r["delta_r_solv_kj_mol"] == pytest.approx(expected)
    ligand = R_KJ_PER_MOL_K * T * (6 * math.log(0.7) - 4 * math.log(0.08))
    assert r["ligand_term_kj_mol"] == pytest.approx(ligand)
    assert r["delta_r_solv_plus_ligands_kj_mol"] == pytest.approx(expected + ligand)
    assert (r["validity_scope"], r["scope"], r["source"]) == (SCOPE, "production", "extension")
    assert (r["reference_form"], r["product_form"], r["product_charge"]) == (
        "cu2_6_wat",
        "cu2_4_cl",
        -2,
    )
    # The pure-water reference itself gets no row.
    assert not any(x["medium_id"] == W for x in reaction_solvation(_rows(), lib))


def test_missing_species_and_absent_ligand(lib):
    rows = reaction_solvation(_rows(), lib)
    # cu2_3_cl is not in the synthetic data: reported, not computed.
    r = _one(rows, "exchange_cu2_3_cl")
    assert r["status"].startswith("not computable: missing")
    assert r["delta_r_solv_kj_mol"] is None
    dry = {**MEDIUM, "wat": (20.0, 0.0)}  # water at infinite dilution (dry medium)
    r = _one(reaction_solvation(_rows(dry), lib))
    assert r["status"] == "computed" and r["ligand_term_kj_mol"] is None
    assert "wat absent" in r["note"]


def test_scope_propagation(lib):
    r = _one(reaction_solvation(_rows(scope="diagnostic"), lib))
    assert r["scope"] == "diagnostic"
    r = _one(reaction_solvation(_rows(validity=""), lib))
    assert r["validity_scope"] == "unverified"


def test_only_exchange_reactions_and_summary(lib):
    ids = evaluated_reactions(lib)
    assert len(ids) == 29 + 35 and all(i.startswith("exchange_") for i in ids)
    rows = reaction_solvation(_rows(), lib)
    s = summary(rows)
    assert s["reactions_evaluated"] == 64 and s["reactions_computed"] == 1


def test_report_section(lib):
    rows = [
        {k: ("" if v is None else str(v)) for k, v in r.items()}
        for r in reaction_solvation(_rows(), lib)
    ]
    text = "\n".join(_reaction_section(rows))
    assert "exchange_cu2_4_cl" in text and "-22.00" in text
    assert "Not computable:" in text
    assert _reaction_section([]) == []
