"""Milestone 3 planning helpers: medium constituents and pilot-based cost estimates."""

import sqlite3

import pytest

from pcb_leaching.config import RunConfig
from pcb_leaching.cosmotherm.planner import medium_components
from pcb_leaching.execution.manifest import _SCHEMA
from pcb_leaching.turbomole.estimate import cost_class, estimate, format_duration

STAGE = "BP_TZVP.tzvp_cosmo"


def _run(**kw):
    base = {
        "name": "t",
        "levels": ["BP_TZVP"],
        "solvents": {"include_generated_variants": True},
        "composition_study": {"dry": True, "hydrated": True, "hydrogen_peroxide": True},
        "references": ["water"],
    }
    base.update(kw)
    return RunConfig.model_validate(base)


def test_medium_components_lists_constituents_even_when_provisional(resolver):
    needed, notes = medium_components(_run(), resolver)
    # Constituents are named whatever the medium status (S03 needs a scenario).
    for sid in ("ch", "cl", "oxa", "mal", "for", "wat", "h2o2"):
        assert sid in needed
    assert "ref_water@353.15K" in needed["wat"]
    assert "s04_for.reported" in needed["for"]
    assert not any(m.endswith("A_dry") for m in needed["h2o2"])
    assert len(notes) == 1 and notes[0].startswith("s03_mal_gly_naoh")


def test_medium_components_with_s03_scenario_needs_hmal_not_oh(resolver):
    cfg = _run(
        solvents={
            "formulations": ["s03_mal_gly_naoh"],
            "include_generated_variants": True,
            "scenarios": {"s03_mal_gly_naoh": "neutralization_zwitterion"},
        }
    )
    needed, notes = medium_components(cfg, resolver)
    assert not notes
    assert {"hmal", "glyzw", "na"} <= set(needed)
    assert "oh" not in needed and "gly" not in needed


def test_cost_class(lib):
    sp = lib.species
    assert cost_class(sp["cu2"]) == "monatomic"
    assert cost_class(sp["cl"]) == "monatomic"
    assert cost_class(sp["wat"]) == "molecule <= 4 atoms"
    assert cost_class(sp["mal"]) == "molecule 5-11 atoms"
    assert cost_class(sp["ch"]) == "molecule >= 12 atoms"
    assert cost_class(sp["cu2_4_cl"]) == "metal CN4 Cl"
    assert cost_class(sp["ni2_6_wat"]) == "metal CN6 H2O"
    assert cost_class(sp["fe3_2_cl_4_wat"]) == "metal CN6 Cl+H2O"


def _manifest(path, rows):
    con = sqlite3.connect(path)
    con.executescript(_SCHEMA)
    for job_id, sid, status, attempts in rows:
        con.execute(
            "INSERT INTO jobs (job_id, backend, kind, species_id, fingerprint, status, workdir,"
            " created, updated) VALUES (?, 'turbomole', ?, ?, 'x', ?, 'w', 't', 't')",
            (job_id, STAGE, sid, status),
        )
        for i, (st, sec) in enumerate(attempts, 1):
            con.execute(
                "INSERT INTO attempts (job_id, attempt, started, elapsed_s, status)"
                " VALUES (?, ?, 't', ?, ?)",
                (job_id, i, sec, st),
            )
    con.commit()
    con.close()


def test_estimate_from_measured_attempts(tmp_path, lib):
    m = tmp_path / "manifest.sqlite"
    _manifest(
        m,
        [
            (f"cu2_4_cl__td_m2__{STAGE}", "cu2_4_cl", "completed", [("completed", 20.0)]),
            (
                f"cu2_3_cl_1_wat__dtd_m2__{STAGE}",
                "cu2_3_cl_1_wat",
                "completed",
                [("invalid_output", 50.0), ("completed", 100.0)],
            ),
            (
                f"cu2_2_cl_4_wat__x_m2__{STAGE}",
                "cu2_2_cl_4_wat",
                "invalid_output",
                [("invalid_output", 1000.0)],
            ),
        ],
    )
    planned = [
        ("cu2_4_cl", "td_m2"),
        ("ni2_4_cl", "td_m3"),
        ("cu2_1_cl_3_wat", "sqpl_m2"),
        ("ni2_2_cl_4_wat", "cis_m3"),
        ("ni2_3_cl", "trig_m3"),  # CN3 Cl: no data -> proxy by nearest atom count
    ]
    e = estimate(lib, planned, STAGE, m)
    cn4 = e.classes["metal CN4 Cl"]
    assert cn4.planned == 2 and cn4.stats()["median_s"] == 20.0
    mixed = e.classes["metal CN4 Cl+H2O"].stats()
    assert mixed["median_s"] == 100.0 and mixed["median_all_attempts_s"] == 150.0
    assert e.classes["metal CN3 Cl"].proxy == "metal CN4 Cl"
    cn6 = e.classes["metal CN6 Cl+H2O"]
    assert cn6.stats() is None and cn6.proxy is None and len(cn6.failed) == 1
    t = e.totals()
    assert t["planned_candidates"] == 5
    assert t["estimated_candidates"] == 3
    assert t["median_s"] == pytest.approx(2 * 20.0 + 100.0)
    assert t["all_attempts_s"] == pytest.approx(2 * 20.0 + 150.0)
    assert t["proxy_candidates"] == 1 and t["proxy_median_s"] == 20.0
    assert t["no_estimate_classes"] == ["metal CN6 Cl+H2O"]
    assert e.already_completed == ["cu2_4_cl/td_m2"]


def test_estimate_without_manifest_is_empty(tmp_path, lib):
    e = estimate(lib, [("wat", "seed1_m1")], STAGE, tmp_path / "missing.sqlite")
    assert e.totals()["estimated_candidates"] == 0
    assert e.totals()["no_estimate_candidates"] == 1


def test_format_duration():
    assert format_duration(5) == "5 s"
    assert format_duration(600) == "10.0 min"
    assert format_duration(7200) == "2.0 h"


def test_qualification_config_matches_production_config():
    from pathlib import Path

    from pcb_leaching.config import load_run_config

    root = Path(__file__).resolve().parents[2] / "configs"
    prod = load_run_config(root / "initial-screening.yaml")
    qual = load_run_config(root / "initial-screening-qualification.yaml")
    assert prod.purpose == "production" and qual.purpose == "qualification"
    assert prod.levels == qual.levels == ["BP_TZVP"]
    assert prod.species == qual.species
    assert prod.solvents == qual.solvents
    assert "solvent_components" in prod.species.collections


def test_estimate_pools_several_manifests(tmp_path, lib):
    m1, m2 = tmp_path / "a.sqlite", tmp_path / "b.sqlite"
    _manifest(m1, [(f"cu2_4_cl__td_m2__{STAGE}", "cu2_4_cl", "completed", [("completed", 10.0)])])
    _manifest(m2, [(f"ni2_4_cl__td_m3__{STAGE}", "ni2_4_cl", "completed", [("completed", 30.0)])])
    e = estimate(lib, [("fe3_4_cl", "td_m6")], STAGE, [m1, m2])
    st = e.classes["metal CN4 Cl"].stats()
    assert st["n"] == 2 and st["median_s"] == 20.0
