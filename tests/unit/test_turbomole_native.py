"""Parsers for native TURBOMOLE files, tested on real TURBOMOLE 2026 outputs.

Fixtures in tests/fixtures/turbomole/tmolex_2026 are native outputs of the reference
installation (TmoleX template jobs for bare ions); license lines are redacted.
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from pcb_leaching.turbomole.cosmofile import check_cosmo, parse_cosmo
from pcb_leaching.turbomole.native import (
    BOHR_ANGSTROM,
    Atom,
    NativeFormatError,
    group_map,
    parse_atom_assignments,
    parse_basis_file,
    parse_coord,
    parse_datagroups,
    parse_job_start,
    read_convergence_file,
    summarize_control,
    summarize_ridft_output,
    write_basis_file,
    write_coord,
)

F = Path(__file__).parents[1] / "fixtures" / "turbomole" / "tmolex_2026"


def text(rel: str) -> str:
    return (F / rel).read_text(encoding="utf-8")


def test_control_groups_and_assignments():
    groups = group_map(parse_datagroups(text("fine17/ag1/tmp.input")))
    atoms = parse_atom_assignments(groups["atoms"])
    assert atoms[0].element == "Ag" and atoms[0].atoms == (1,)
    assert atoms[0].settings == {"jbas": "ag def-TZVP", "basis": "ag def-TZVP", "ecp": "ag def-ecp"}
    radii = parse_atom_assignments(groups["cosmo_atoms"])
    assert radii[0].settings == {"radius": "2.223"}


def test_post_run_occupation_and_spin():
    cu = summarize_control(text("fine17/cu2/job_0001/control"))
    assert (cu.occupation.scheme, cu.occupation.alpha, cu.occupation.beta) == ("uhf", 14, 13)
    assert cu.occupation.multiplicity == 2 and cu.ssquare == pytest.approx(0.75)
    assert cu.charge_from_ridft == pytest.approx(2.0)
    assert cu.last_energy == pytest.approx(-1640.156808143)
    fe = summarize_control(text("fine17/fe3/job_0001/control"))
    assert fe.occupation.multiplicity == 6  # high-spin d5 chosen by ridft
    ag = summarize_control(text("fine17/ag1/job_0000/control"))
    assert ag.occupation.scheme == "closed" and ag.occupation.closed == 9  # 18 valence e


def test_basis_ecp_blocks_and_core_electrons():
    blocks = parse_basis_file(text("fine17/ag1/job_0000/basis"))
    kinds = {(b.kind, b.element, b.name): b for b in blocks}
    assert kinds[("ecp", "Ag", "def-ecp")].ncore == 28
    sn_svp = {
        b.name: b for b in parse_basis_file(text("svp/sn4/job_0001/basis")) if b.kind == "ecp"
    }
    assert sn_svp["def-ecp"].ncore == 46  # large core: bare Sn(IV) has no valence electrons
    sn_tz = {
        b.name: b for b in parse_basis_file(text("fine17/sn4/job_0000/basis")) if b.kind == "ecp"
    }
    assert sn_tz["def2-ecp"].ncore == 28
    aux = parse_basis_file(text("fine17/ag1/job_0001/auxbasis"))
    assert [(b.kind, b.element, b.name) for b in aux] == [("jbas", "Ag", "def2-TZVPD")]


def test_basis_file_round_trip():
    blocks = [b for b in parse_basis_file(text("fine17/cu2/job_0001/basis"))]
    again = parse_basis_file(write_basis_file("basis", blocks))
    assert again == blocks


def test_coord_round_trip_and_units():
    atoms = [Atom("Cu", 0.0, 0.0, 0.0), Atom("Cl", 0.0, 0.0, 2.25)]
    back = parse_coord(write_coord(atoms))
    assert [a.element for a in back] == ["Cu", "Cl"]
    assert back[1].z == pytest.approx(2.25, abs=1e-10)
    assert "4.25188378" in write_coord(atoms)  # 2.25 A in bohr
    with pytest.raises(NativeFormatError):
        parse_coord("$title\n$end\n")


def test_program_output_markers():
    ok = summarize_ridft_output(text("fine17/ag1/job_0001/ridft.out"))
    assert ok.finished and ok.scf_converged and not ok.errors
    assert ok.total_energy == pytest.approx(-146.91569455055)
    bad = summarize_ridft_output(text("svp/sn4/job_0001/ridft.out"))
    assert not bad.scf_converged and "Assignment of occupation numbers failed" in bad.errors
    assert read_convergence_file(text("fine17/ag1/job_0000/converged")) is True
    assert read_convergence_file(text("fine17/cu2/job_0000/not.converged")) is False
    start = parse_job_start(text("fine17/ag1/job_0000/job.start"))
    assert start["jobex_call"] == "jobex -level scf -ri -c 200 -energy 6 -gcart 3"
    assert start["module_directory"].endswith("bin/i686-apple-darwin")


@pytest.mark.parametrize(
    "rel,fine,charge",
    [
        ("fine17/ag1/job_0000/job_0000.cosmo", False, 1),
        ("fine17/ag1/job_0001/out_fine.cosmo", True, 1),
        ("fine17/cu2/job_0001/out_fine.cosmo", True, 2),
        ("fine17/fe3/job_0001/out_fine.cosmo", True, 3),
        ("svp/ag1/job_0001/job_0001.cosmo", False, 1),
    ],
)
def test_native_cosmo_files_pass_checks(rel, fine, charge):
    cf = parse_cosmo(text(rel))
    assert cf.is_fine_cavity is fine
    checks = check_cosmo(cf, expected_charge=charge, require_fine=fine, expected_functional="b-p")
    assert all(c.ok for c in checks), [c for c in checks if not c.ok]


def test_cosmo_area_units_are_bohr_in_cosmo_data():
    # Bare ion: the summed segment area is the sphere 4 pi R^2 in A^2 and $cosmo_data area is
    # the same surface in bohr^2. This fixes the native unit convention used by check_cosmo.
    cf = parse_cosmo(text("fine17/ag1/job_0001/out_fine.cosmo"))
    r = cf.atoms[0].radius
    seg_area = sum(s.area for s in cf.segments)
    assert seg_area == pytest.approx(4 * math.pi * r**2, rel=5e-3)  # FINE grid: 0.2 %
    assert cf.number("area") == pytest.approx(seg_area / BOHR_ANGSTROM**2, abs=0.02)


def test_cosmo_checks_detect_problems():
    cf = parse_cosmo(text("fine17/cu2/job_0001/out_fine.cosmo"))
    failed = {c.name for c in check_cosmo(cf, expected_charge=1, require_fine=False) if not c.ok}
    assert failed == {"gauss_law", "cavity_version"}
    truncated = text("fine17/cu2/job_0001/out_fine.cosmo").split("$segment_information")[0]
    with pytest.raises(NativeFormatError):
        parse_cosmo(truncated)
