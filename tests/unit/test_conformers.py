"""Published conformer ensembles (Milestone 5)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from pcb_leaching.cosmotherm.planner import project_files
from pcb_leaching.errors import PcbLeachingError
from pcb_leaching.library.conformers import add_ensemble, ensemble_sha256
from pcb_leaching.provenance import sha256_file
from pcb_leaching.turbomole.pipeline import library_readiness

INFO = "prog.: ridft;A-mat. vers.:1.0;cav. vers.:1.0;ridft;b-p;def-TZVP"


def _cosmo(x: float = 1.8, radius_o: str = "1.72000", info: str = INFO) -> str:
    """A minimal water COSMO file with the sections the ensemble checks read."""
    return (
        f"$info\n{info}\n$cosmo\n  epsilon=infinity\n  rsolv= 1.30\n$cosmo_data\n  area= 80.0\n"
        "$coord_rad\n#atom   x   y   z  element  radius [A]\n"
        f"  1 0.0 0.0 0.0 o {radius_o}\n  2 {x} 0.0 0.0 h 1.30000\n  3 -0.5 1.7 0.0 h 1.30000\n"
        "$coord_car\n$screening_charge\n$cosmo_energy\n$segment_information\n"
        "# n atom position (X, Y, Z) charge area charge/area potential\n"
        "  1 1 0.0 0.0 0.0 0.001 1.0 0.001 0.0\n  2 2 0.0 0.0 0.0 -0.001 1.0 -0.001 0.0\n"
    )


def _library(tmp_path: Path) -> Path:
    lib = tmp_path / "library"
    d = lib / "cosmo" / "BP_TZVP"
    d.mkdir(parents=True)
    (d / "wat.cosmo").write_text(_cosmo())
    entry = {
        "species_id": "wat",
        "candidate_id": "seed1_m1",
        "formula": "H2O",
        "charge": 0,
        "cosmo_file": "wat.cosmo",
        "cosmo_sha256": sha256_file(d / "wat.cosmo"),
        "readiness": "unverified",
    }
    doc = {"schema": 1, "level": "BP_TZVP", "entries": {"wat": entry}}
    (d / "manifest.json").write_text(json.dumps(doc))
    return lib


def _entry(lib: Path) -> dict:
    return json.loads((lib / "cosmo" / "BP_TZVP" / "manifest.json").read_text())["entries"]["wat"]


def test_published_set_replaces_the_file_in_planning(tmp_path):
    lib = _library(tmp_path)
    folder = lib / "conformers" / "BP_TZVP" / "wat"
    folder.mkdir(parents=True)
    for k, x in ((0, 1.81), (1, 1.79)):
        (folder / f"wat_c{k}.cosmo").write_text(_cosmo(x))
    rec = add_ensemble(lib, "BP_TZVP", "wat", folder, _entry(lib), "COSMOconf test")
    assert rec["kind"] == "conformer_set"
    assert rec["conformers"] == [f"conformers/BP_TZVP/wat/wat_c{k}.cosmo" for k in (0, 1)]
    ready = library_readiness(lib)["BP_TZVP"]["wat"]
    assert ready["readiness"] == "unverified"
    assert ready["cosmo_sha256"] == ensemble_sha256(sorted(folder.glob("*.cosmo")))
    assert ready["candidate_id"] == "seed1_m1"  # the rest of the entry is kept
    f = project_files(library_readiness(lib), lib)["BP_TZVP"]["wat"]
    assert [p.name for p in f.conformers] == ["wat_c0.cosmo", "wat_c1.cosmo"]
    assert f.path == folder / "wat_c0.cosmo" and f.sha256 == ready["cosmo_sha256"]
    # A changed conformer makes the set stale.
    (folder / "wat_c1.cosmo").write_text(_cosmo(1.70))
    assert library_readiness(lib)["BP_TZVP"]["wat"]["readiness"] == "stale"


def test_qualification_overlay_validates_the_exact_set(tmp_path):
    lib = _library(tmp_path)
    folder = lib / "conformers" / "BP_TZVP" / "wat"
    folder.mkdir(parents=True)
    for k, x in ((0, 1.81), (1, 1.79)):
        (folder / f"wat_c{k}.cosmo").write_text(_cosmo(x))
    rec = add_ensemble(lib, "BP_TZVP", "wat", folder, _entry(lib), "COSMOconf test")
    cdir = lib / "compatibility"
    cdir.mkdir()
    q = {"status": "validated", "scope": "full", "cosmo_sha256": rec["cosmo_sha256"]}
    compat = {"entries": {"BP_TZVP": {"wat": q}}}
    (cdir / "compatibility.json").write_text(json.dumps(compat))
    assert library_readiness(lib)["BP_TZVP"]["wat"]["readiness"] == "validated"
    # The old single file's qualification does not carry over to the set.
    compat["entries"]["BP_TZVP"]["wat"]["cosmo_sha256"] = _entry(lib)["cosmo_sha256"]
    (cdir / "compatibility.json").write_text(json.dumps(compat))
    assert library_readiness(lib)["BP_TZVP"]["wat"]["readiness"] == "unverified"


def test_single_file_is_a_replacement_structure(tmp_path):
    lib = _library(tmp_path)
    folder = lib / "conformers" / "BP_TZVP" / "wat"
    folder.mkdir(parents=True)
    (folder / "wat_c0.cosmo").write_text(_cosmo(1.85))
    rec = add_ensemble(lib, "BP_TZVP", "wat", folder, _entry(lib), "COSMOconf test")
    assert rec["kind"] == "replacement_structure"
    assert rec["cosmo_sha256"] == sha256_file(folder / "wat_c0.cosmo")
    f = project_files(library_readiness(lib), lib)["BP_TZVP"]["wat"]
    assert f.conformers == () and f.path == folder / "wat_c0.cosmo"


@pytest.mark.parametrize(
    ("kwargs", "problem"),
    [
        ({"radius_o": "1.80000"}, "radii"),
        ({"info": "prog.: ridft;b-p;def-SV(P)"}, "program line"),
    ],
)
def test_mismatched_files_are_refused(tmp_path, kwargs, problem):
    lib = _library(tmp_path)
    folder = lib / "conformers" / "BP_TZVP" / "wat"
    folder.mkdir(parents=True)
    (folder / "wat_c0.cosmo").write_text(_cosmo(**kwargs))
    with pytest.raises(PcbLeachingError, match=problem):
        add_ensemble(lib, "BP_TZVP", "wat", folder, _entry(lib), "test")
    entry = {**_entry(lib), "charge": 1}
    (folder / "wat_c0.cosmo").write_text(_cosmo())
    with pytest.raises(PcbLeachingError, match="screening charge"):
        add_ensemble(lib, "BP_TZVP", "wat", folder, entry, "test")
