"""Reader for the installed TURBOMOLE basis library, verified against native evidence."""

from __future__ import annotations

import json

import pytest
from conftest import TMOLEX_FIXTURES

from pcb_leaching.turbomole.basisdata import load_combined, load_store
from pcb_leaching.turbomole.evidence import harvest, write_harvest
from pcb_leaching.turbomole.inputs import build_stage_input
from pcb_leaching.turbomole.library import (
    TurbomoleLibrary,
    blocks_equal,
    verify_library,
    write_verification,
)
from pcb_leaching.turbomole.protocols import load_registry

H_TZVP = "   3  s\n  34.0613410  .60251978E-02\n   5.1235746  .45021094E-01\n   1  p\n   .8   1.0\n"


def _native_cu_tzvp() -> str:
    store = load_store(_EV)
    return store.block("basis", "Cu", "def-TZVP").block.body


_EV = None


@pytest.fixture()
def setup(tmp_path):
    global _EV
    ev = tmp_path / "evidence"
    write_harvest(harvest([TMOLEX_FIXTURES], ["fixtures"]), ev, "fixtures")
    _EV = ev
    store = load_store(ev)
    tm = tmp_path / "TURBOMOLE"
    for d in ("basen", "jbasen"):
        (tm / d).mkdir(parents=True)
    # Library layout as in TURBOMOLE 2026: aliases, comments and "->" includes.
    cu = store.block("basis", "Cu", "def-TZVP").block.body.rstrip("\n").splitlines()
    split = next(i for i, ln in enumerate(cu) if ln.split()[:2] == ["1", "p"] and i > len(cu) - 4)
    (tm / "basen" / "cu").write_text(
        "$basis\n#\n# BASIS SET LIBRARY FOR COPPER\n*\n# available basis sets\n*\n"
        "cu def-TZVP\ncu def2-mTZVP\n# comment\n*\n-> cu TZV\n-> cu P\n*\n"
        "cu TZV\n*\n" + "\n".join(cu[:split]) + "\n*\n"
        "cu P\n# additional p\n*\n" + "\n".join(cu[split:]) + "\n*\n$end\n"
    )
    jb = store.block("jbas", "Cu", "def-TZVP").block.body
    (tm / "jbasen" / "cu").write_text(f"$jbas\n*\ncu universal\ncu def-TZVP\n*\n{jb}*\n$end\n")
    (tm / "basen" / "h").write_text(f"$basis\n*\nh def-TZVP\n*\n{H_TZVP}*\n$end\n")
    (tm / "jbasen" / "h").write_text(f"$jbas\n*\nh def-TZVP\n*\n{H_TZVP}*\n$end\n")
    radii = tmp_path / "radii.cosmo"
    radii.write_text(
        "# test\nh  1.3    2   0.0018\ncu 2.223  0  -1.0\nag 2.223 0 -1.0\n"
        "fe 2.223 0 -1.0\nsn 2.550 0 -1.0\n"
    )
    return tm, radii, store


def test_includes_and_aliases_reproduce_native_block(setup):
    tm, radii, store = setup
    lib = TurbomoleLibrary(tm, radii)
    native = store.block("basis", "Cu", "def-TZVP").block.body
    assert blocks_equal(lib.block("basis", "Cu", "def-TZVP").body, native)
    assert blocks_equal(lib.block("basis", "Cu", "def2-mTZVP").body, native)  # alias
    assert lib.block("basis", "Cu", "def2-TZVPD") is None
    assert not blocks_equal(lib.block("basis", "Cu", "TZV").body, native)  # P shell missing


def test_verification_and_combined_store(setup, tmp_path):
    tm, radii, store = setup
    v = verify_library(TurbomoleLibrary(tm, radii), store)
    fam = v.families["basis def-TZVP"]
    assert fam["matched"] == ["Cu"] and fam["missing"] == ["Ag"]
    assert not fam["verified"]  # a harvested element missing from the library fails the family
    vpath = tmp_path / "ver.json"
    write_verification(v, vpath)
    data = json.loads(vpath.read_text())
    data["passed_families"] = ["basis def-TZVP", "jbas def-TZVP"]  # as if Ag were present
    data["radii_passed"] = True
    vpath.write_text(json.dumps(data))
    combined = load_combined(tmp_path / "evidence", tm, vpath)
    assert combined.library is not None
    ref = combined.block("basis", "H", "def-TZVP")
    assert ref is not None and ref.sources[0].startswith("library:basis/h@")
    assert combined.radius("H") == 1.3 and combined.radius_quality("Cu") == "some guess"
    assert not combined.ecp_exists("H", "def-ecp")
    reg = load_registry()
    si = build_stage_input(
        stage=reg.resolve("BP_TZVP", "tzvp_cosmo"),
        common=reg.registry.common,
        store=combined,
        title="t",
        atoms=None,
        elements=["Cu", "H"],
        charge=0,
        multiplicity=1,
        monatomic=False,
    )
    assert si.block_sources["basis Cu def-TZVP"] == ["fixtures"]  # evidence wins
    assert si.radius_quality == {"Cu": "some guess", "H": "optimized"}
    # A changed library file makes the verification stale: library disabled.
    (tm / "basen" / "cu").write_text((tm / "basen" / "cu").read_text() + "\n")
    stale = load_combined(tmp_path / "evidence", tm, vpath)
    assert stale.library is None and "changed since verification" in stale.library_problem
    assert "no native basis evidence for H" in stale.block_problem("basis", "H", "def-TZVP")


def test_mismatch_fails_family(setup):
    tm, radii, store = setup
    p = tm / "jbasen" / "cu"
    body = store.block("jbas", "Cu", "def-TZVP").block.body
    first = next(t for ln in body.splitlines() for t in ln.split() if "." in t)
    p.write_text(p.read_text().replace(first, repr(float(first) * 1.001), 1))
    v = verify_library(TurbomoleLibrary(tm, radii), store)
    assert v.families["jbas def-TZVP"]["mismatched"] == ["Cu"]
    assert not v.families["jbas def-TZVP"]["verified"]
