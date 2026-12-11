"""Evidence harvest, protocol registry and native input generation."""

from __future__ import annotations

import json

import pytest
from conftest import TMOLEX_FIXTURES, write_synthetic_evidence

from pcb_leaching.turbomole.basisdata import load_store
from pcb_leaching.turbomole.evidence import harvest, write_harvest
from pcb_leaching.turbomole.inputs import (
    InputBlocked,
    build_stage_input,
    compare_controls,
    count_electrons,
)
from pcb_leaching.turbomole.native import Atom, parse_basis_file
from pcb_leaching.turbomole.protocols import load_registry
from pcb_leaching.turbomole.reference import verify_inputs


@pytest.fixture()
def store(tmp_path):
    write_harvest(harvest([TMOLEX_FIXTURES], ["fixtures"]), tmp_path, "fixtures")
    return load_store(tmp_path)


def test_registry_chains_and_evidence_hashes():
    reg = load_registry()
    assert [s.key for s in reg.chain("BP_TZVP")] == ["BP_TZVP.tzvp_cosmo"]
    assert [s.key for s in reg.chain("BP_TZVPD_FINE")] == [
        "BP_TZVP.tzvp_cosmo",
        "BP_TZVPD_FINE.fine_sp",
    ]
    assert reg.protocol("BP_SVP_AM1").status == "blocked"
    assert reg.protocol("BP_TZVPD_FINE").opt_in
    fine = reg.resolve("BP_TZVPD_FINE", "fine_sp").spec
    assert (
        fine.basis == "def2-TZVPD" and fine.isorad and fine.use_contcav and fine.require_fine_cavity
    )


def test_harvest_templates_and_blocks(store, tmp_path):
    ev = json.loads((tmp_path / "fixtures" / "evidence.json").read_text())
    reg = load_registry().registry
    shas = {t["sha256"] for t in ev["templates"]}
    assert reg.evidence_sources["tmolex_template_bp_tzvpd_fine"].sha256 in shas
    assert reg.evidence_sources["tmolex_template_am1_svp"].sha256 in shas
    # Identical bodies under different names (Ag def-ecp/def2-ecp) are both kept.
    assert store.block("ecp", "Ag", "def-ecp") and store.block("ecp", "Ag", "def2-ecp")
    assert store.radius("Cu") == 2.223 and store.radius("Sn") == 2.55
    assert ev["summary"]["conflicts"] == []


def test_tampered_block_is_ignored(tmp_path):
    write_harvest(harvest([TMOLEX_FIXTURES], ["fixtures"]), tmp_path, "fixtures")
    store = load_store(tmp_path)
    ref = store.block("basis", "Cu", "def-TZVP")
    (tmp_path / "blocks" / f"{ref.sha256}.txt").write_text("edited\n")
    assert load_store(tmp_path).block("basis", "Cu", "def-TZVP") is None


def test_generated_controls_match_native_references(store):
    results = verify_inputs(store, load_registry())
    by_job = {r.job.replace("\\", "/").split("tmolex_2026/")[-1]: r for r in results}
    for job in (
        "fine17/ag1/job_0000",
        "fine17/ag1/job_0001",
        "fine17/cu2/job_0000",
        "fine17/cu2/job_0001",
    ):
        assert by_job[job].status == "match", by_job[job]
    assert by_job["fine17/sn4/job_0000"].status == "skipped"  # def2-TZVPP manual override


def test_pre_run_control_differs_only_by_declared_occupation(store):
    reg = load_registry()
    si = build_stage_input(
        stage=reg.resolve("BP_TZVP", "tzvp_cosmo"),
        common=reg.registry.common,
        store=store,
        title="ag1",
        atoms=[Atom("Ag", 0, 0, 0)],
        elements=["Ag"],
        charge=1,
        multiplicity=1,
        monatomic=True,
    )
    ref = (TMOLEX_FIXTURES / "fine17" / "ag1" / "tmp.input").read_text()
    diffs = compare_controls(si.control, ref)
    assert [d.group for d in diffs] == ["closed"] and diffs[0].declared
    assert si.commands == [["ridft"]]  # monatomic: no one-atom jobex optimization
    native = parse_basis_file((TMOLEX_FIXTURES / "fine17/ag1/job_0000/basis").read_text())
    assert parse_basis_file(si.basis) == native


def test_electron_counting_with_ecps():
    # Sn(IV) with the def-ecp large core (ncore 46) has no valence electrons.
    with pytest.raises(InputBlocked, match="no valence electrons"):
        count_electrons(["Sn"], 4, 1, {"Sn": 46})
    sn = count_electrons(["Sn"], 4, 1, {"Sn": 28})
    assert sn.valence == 18 and sn.alpha == sn.beta == 9
    pb = count_electrons(["Pb"], 2, 1, {"Pb": 78})
    assert pb.valence == 2
    fe = count_electrons(["Fe"], 3, 6, {})
    assert (fe.alpha, fe.beta) == (14, 9)  # as chosen by ridft for the native Fe3+ job
    with pytest.raises(InputBlocked, match="impossible"):
        count_electrons(["Cu"], 2, 1, {})
    snc = count_electrons(["Sn", "Cl", "Cl", "Cl", "Cl", "Cl", "Cl"], -2, 1, {"Sn": 46})
    assert snc.valence == 4 + 6 * 17 + 2


def test_missing_evidence_blocks(store):
    reg = load_registry()
    with pytest.raises(InputBlocked) as exc:
        build_stage_input(
            stage=reg.resolve("BP_TZVP", "tzvp_cosmo"),
            common=reg.registry.common,
            store=store,
            title="w",
            atoms=None,
            elements=["O", "H", "H"],
            charge=0,
            multiplicity=1,
            monatomic=False,
        )
    msg = str(exc.value)
    assert "no native basis evidence for O def-TZVP" in msg
    assert "no native COSMO radius evidence for H" in msg


def test_polyatomic_control(tmp_path):
    write_synthetic_evidence(tmp_path)
    write_harvest(harvest([TMOLEX_FIXTURES], ["fixtures"]), tmp_path, "fixtures")
    store = load_store(tmp_path)
    reg = load_registry()
    atoms = [Atom("Cu", 0, 0, 0), Atom("Cl", 0, 0, 2.2), Atom("Cl", 0, 0, -2.2)]
    si = build_stage_input(
        stage=reg.resolve("BP_TZVP", "tzvp_cosmo"),
        common=reg.registry.common,
        store=store,
        title="cucl2",
        atoms=atoms,
        elements=["Cu", "Cl", "Cl"],
        charge=0,
        multiplicity=2,
        monatomic=False,
    )
    assert si.commands == [
        ["jobex", "-level", "scf", "-ri", "-c", "200", "-energy", "6", "-gcart", "3"]
    ]
    assert "cl 2-3 \\\n   jbas = cl def-TZVP" in si.control
    assert (
        "$uhf" in si.control and " a       1-32 " in si.control and " a       1-31 " in si.control
    )
    assert "cl 2-3 \\\nradius=2.05" in si.control
