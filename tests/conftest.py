"""Shared fixtures. Integration tests are opt-in even when licensed binaries are present."""

from __future__ import annotations

import pytest

from pcb_leaching.compositions.resolver import CompositionResolver, load_catalog
from pcb_leaching.library.loader import load_library


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--run-integration",
        action="store_true",
        default=False,
        help="Run tests marked 'integration' (requires configured licensed executables).",
    )


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    if config.getoption("--run-integration"):
        return
    skip = pytest.mark.skip(
        reason="integration test: opt in with --run-integration (unverified, not passed)"
    )
    for item in items:
        if "integration" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(scope="session")
def lib():
    return load_library()


@pytest.fixture(scope="session")
def resolver(lib):
    return CompositionResolver(load_catalog(), lib)


# --- TURBOMOLE test helpers -------------------------------------------------------------------

FIXTURES = __import__("pathlib").Path(__file__).parent / "fixtures"
TMOLEX_FIXTURES = FIXTURES / "turbomole" / "tmolex_2026"
FAKE_TURBOMOLE = __import__("pathlib").Path(__file__).parent / "fakes" / "fake_turbomole.py"


def write_synthetic_evidence(store, elements=("H", "C", "N", "O", "Cl"), name="synthetic"):
    """Write a clearly synthetic evidence set (NOT native data) for pipeline tests."""
    import json

    from pcb_leaching.turbomole.evidence import block_digest

    radii = {"H": 1.3, "C": 2.0, "N": 1.83, "O": 1.72, "Cl": 2.05, "Na": 2.2}
    (store / "blocks").mkdir(parents=True, exist_ok=True)
    (store / name).mkdir(parents=True, exist_ok=True)
    blocks = {}
    for el in elements:
        for kind in ("basis", "jbas"):
            for bname in ("def-TZVP", "def2-TZVPD"):
                body = f"# synthetic {kind} {el} {bname}\n 1  s\n  1.0  1.0\n"
                d = block_digest(kind, el, bname, body)
                (store / "blocks" / f"{d}.txt").write_text(body, encoding="utf-8", newline="\n")
                blocks[d] = {"kind": kind, "element": el, "name": bname, "ncore": None}
    job = {
        "path": f"{name}/job",
        "role": "job",
        "cosmo_radii": {el: radii[el] for el in elements},
        "stage_key": "synthetic",
    }
    data = {"summary": {"synthetic": True}, "blocks": blocks, "templates": [], "jobs": [job]}
    (store / name / "evidence.json").write_text(json.dumps(data), encoding="utf-8")


def install_fake_turbomole(root):
    """A fake $TURBODIR with scripts/{sysname,jobex} and bin/fakearch/ridft wrappers."""
    import os
    import stat
    import sys

    (root / "scripts").mkdir(parents=True)
    (root / "bin" / "fakearch").mkdir(parents=True)
    for rel in ("scripts/sysname", "scripts/jobex", "bin/fakearch/ridft"):
        p = root / rel
        p.write_text(
            f"#!{sys.executable}\nimport runpy, sys\nsys.argv = [{str(FAKE_TURBOMOLE)!r}, "
            f"{p.name!r}] + sys.argv[1:]\nrunpy.run_path({str(FAKE_TURBOMOLE)!r}, "
            "run_name='__main__')\n"
        )
        p.chmod(p.stat().st_mode | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)
    return os.fspath(root)


# --- COSMOtherm test helpers -----------------------------------------------------------------

FAKE_COSMOTHERM = __import__("pathlib").Path(__file__).parent / "fakes" / "fake_cosmotherm.py"


def install_fake_cosmotherm(root, mode="ok"):
    """A fake COSMOtherm tree: BIN-LINUX/cosmotherm, CTDATA-FILES/*.ctd, licensefiles/.

    The CTD files are placeholders, not parameter sets. ``mode`` is written next to the
    executable because the runner starts it with a minimal environment.
    """
    import stat
    import sys

    (root / "BIN-LINUX").mkdir(parents=True)
    (root / "CTDATA-FILES").mkdir()
    (root / "licensefiles").mkdir()
    for name in ("BP_TZVP_26.ctd", "BP_TZVPD_FINE_26.ctd", "BP_SVP_AM1_26.ctd"):
        (root / "CTDATA-FILES" / name).write_text(f"synthetic placeholder {name}\n")
    exe = root / "BIN-LINUX" / "cosmotherm"
    exe.write_text(
        f"#!{sys.executable}\nimport runpy\n"
        f"runpy.run_path({str(FAKE_COSMOTHERM)!r}, run_name='__main__',"
        f" init_globals={{'MODE_FILE': {str(exe.parent / 'mode')!r}}})\n"
    )
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC | stat.S_IXGRP | stat.S_IXOTH)
    (root / "BIN-LINUX" / "mode").write_text(mode)
    return exe
