import json
import struct
from pathlib import Path

import pytest

from pcb_leaching.config import ProjectConfig, ResolvedValue, resolve_software
from pcb_leaching.doctor import run_doctor
from pcb_leaching.platform import (
    PlatformInfo,
    candidate_defaults,
    inspect_binary,
    native_compatibility_hint,
)

MAC = PlatformInfo("Darwin", "25.0", "arm64", "3.12.0", "/usr/bin/python3")
ELF_X86_64 = b"\x7fELF\x02\x01\x01" + b"\x00" * 11 + struct.pack("<H", 0x3E) + b"\x00" * 64
MACHO_ARM64 = b"\xcf\xfa\xed\xfe" + struct.pack("<i", 0x0100000C) + b"\x00" * 64
FAT = (
    b"\xca\xfe\xba\xbe"
    + struct.pack(">I", 2)
    + struct.pack(">i", 0x01000007)
    + b"\x00" * 16
    + struct.pack(">i", 0x0100000C)
    + b"\x00" * 16
)


def _file(path: Path, data: bytes = b"", mode: int = 0o755) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    path.chmod(mode)
    return path


@pytest.mark.parametrize(
    ("data", "kind", "arch"),
    [
        (ELF_X86_64, "elf", ("x86_64",)),
        (MACHO_ARM64, "mach-o", ("arm64",)),
        (FAT, "mach-o-universal", ("x86_64", "arm64")),
        (b"#!/bin/sh\necho\n", "script", ()),
        (b"MZ\x90\x00", "pe", ()),
        (b"hello", "unknown", ()),
    ],
)
def test_inspect_binary(tmp_path, data, kind, arch):
    fmt = inspect_binary(_file(tmp_path / "x", data))
    assert (fmt.kind, fmt.architectures) == (kind, arch)


def test_compatibility_hints(tmp_path):
    elf = inspect_binary(_file(tmp_path / "e", ELF_X86_64))
    assert "cannot run natively" in native_compatibility_hint(elf, MAC)
    x86 = inspect_binary(
        _file(
            tmp_path / "m",
            MACHO_ARM64.replace(struct.pack("<i", 0x0100000C), struct.pack("<i", 0x01000007)),
        )
    )
    assert "Rosetta" in native_compatibility_hint(x86, MAC)
    assert native_compatibility_hint(inspect_binary(_file(tmp_path / "u", FAT)), MAC) is None


def test_candidate_defaults_mac_keeps_bin_linux():
    d = candidate_defaults("Darwin")
    assert d.cosmotherm_executable.parts[-2] == "BIN-LINUX"


@pytest.fixture
def fake_install(tmp_path):
    apps = tmp_path / "Apps With Space ż"
    tm = apps / "TmoleX2026" / "TURBOMOLE"
    _file(tm / "scripts" / "sysname", b"#!/bin/sh\necho arm64-darwin\n")
    for prog in ("define", "ridft", "jobex", "dscf"):
        _file(tm / "bin" / "arm64-darwin" / prog, MACHO_ARM64)
    (tm / "basen").mkdir()
    calc = _file(tm / "calculate_3.1_darwin" / "calculate", MACHO_ARM64)
    ct = apps / "COSMOtherm2026"
    exe = _file(ct / "COSMOtherm" / "BIN-LINUX" / "cosmotherm", ELF_X86_64)
    ctdata = ct / "COSMOtherm" / "CTDATA-FILES"
    _file(ctdata / "BP_TZVP_26.ctd", b"ctd tzvp", 0o644)
    _file(ctdata / "BP_SVP_AM1_26.ctd", b"ctd svp", 0o644)
    _file(ctdata / "BP_TZVPD_FINE_25.ctd", b"older", 0o644)
    _file(ct / "licensefiles" / "license.dat", b"SECRET-LICENSE-KEY", 0o600)
    _file(ct / "doc" / "COSMOtherm_UserManual.pdf", b"%PDF", 0o644)
    _file(ct / "COSMOtherm" / "examples" / "h2o.inp", b"ctd=BP_TZVP_26.ctd", 0o644)
    return {
        "turbomole_root": ResolvedValue(tm, "override"),
        "turbomole_calculate": ResolvedValue(calc, "override"),
        "cosmotherm_executable": ResolvedValue(exe, "override"),
        "cosmotherm_parameter_directory": ResolvedValue(ctdata, "override"),
        "cosmotherm_license_directory": ResolvedValue(ct / "licensefiles", "override"),
    }


def test_doctor_fake_installation(fake_install):
    rep = run_doctor(fake_install, MAC)
    status = {(c.group, c.name): c.status for c in rep.checks}
    assert rep.gate["turbomole"] == "located"
    assert rep.gate["cosmotherm"] == "located"
    assert status[("turbomole", "bin/arm64-darwin")] == "ok"
    assert status[("turbomole", "calculate_driver")] == "ok"
    assert status[("cosmotherm", "executable")] == "warning"  # ELF on macOS needs explanation
    assert status[("cosmotherm", "ctd/BP_TZVP")] == "ok"
    assert status[("cosmotherm", "ctd/BP_TZVPD_FINE")] == "blocked"  # no silent substitution
    fine = next(c for c in rep.checks if c.name == "ctd/BP_TZVPD_FINE")
    assert "BP_TZVPD_FINE_25.ctd" in fine.detail
    assert {c["level"] for c in rep.ctd_files} == {"BP_TZVP", "BP_SVP_AM1"}
    assert any(p.endswith("COSMOtherm_UserManual.pdf") for p in rep.documentation)
    assert any(p.endswith("h2o.inp") for p in rep.native_reference_inputs)
    dumped = json.dumps(rep.to_dict(), default=str)
    assert "SECRET-LICENSE-KEY" not in dumped
    assert rep.blocked


def test_doctor_nothing_configured():
    paths = resolve_software(ProjectConfig(), env={}, system="Linux")
    rep = run_doctor(paths, PlatformInfo("Linux", "6", "x86_64", "3.12", "py"))
    assert rep.gate["turbomole"] == "blocked" and rep.gate["cosmotherm"] == "blocked"
