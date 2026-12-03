"""Platform information, candidate installation defaults and executable inspection.

Candidate paths are *unverified* defaults (spec Section 3). Nothing here executes a licensed
program; executables are inspected only by reading their header bytes.
"""

from __future__ import annotations

import platform as _platform
import struct
import sys
from dataclasses import dataclass
from pathlib import Path, PureWindowsPath


@dataclass(frozen=True)
class PlatformInfo:
    system: str  # "Darwin", "Windows", "Linux", ...
    release: str
    machine: str
    python_version: str
    python_executable: str

    @property
    def is_macos(self) -> bool:
        return self.system == "Darwin"

    @property
    def is_windows(self) -> bool:
        return self.system == "Windows"


def current_platform() -> PlatformInfo:
    return PlatformInfo(
        system=_platform.system(),
        release=_platform.release(),
        machine=_platform.machine(),
        python_version=_platform.python_version(),
        python_executable=sys.executable,
    )


@dataclass(frozen=True)
class CandidateDefaults:
    turbomole_root: Path | None = None
    turbomole_calculate: Path | None = None
    cosmotherm_executable: Path | None = None
    cosmotherm_parameter_directory: Path | None = None
    cosmotherm_license_directory: Path | None = None
    note: str = ""


_MAC_TMOLEX = Path("/Applications/BIOVIA/TmoleX2026")
_MAC_CT = Path("/Applications/BIOVIA/COSMOtherm2026")
_WIN_TMOLEX = PureWindowsPath(r"C:\Program Files\BIOVIA\TmoleX2026")


def candidate_defaults(system: str) -> CandidateDefaults:
    """OS-specific candidate defaults (lowest precedence). Presence is never assumed."""
    if system == "Darwin":
        return CandidateDefaults(
            turbomole_root=_MAC_TMOLEX / "TURBOMOLE",
            turbomole_calculate=_MAC_TMOLEX / "TURBOMOLE" / "calculate_3.1_darwin" / "calculate",
            # BIN-LINUX is the documented candidate path for the reference macOS installation.
            cosmotherm_executable=_MAC_CT / "COSMOtherm" / "BIN-LINUX" / "cosmotherm",
            cosmotherm_parameter_directory=_MAC_CT / "COSMOtherm" / "CTDATA-FILES",
            cosmotherm_license_directory=_MAC_CT / "licensefiles",
            note="Reference macOS installation candidates (spec Section 3.1); unverified.",
        )
    if system == "Windows":
        return CandidateDefaults(
            turbomole_root=Path(str(_WIN_TMOLEX / "TURBOMOLE")),
            note=(
                "Candidate Windows TmoleX root only. TURBOMOLE driver, COSMOtherm executable and "
                "license paths are not established and must be configured explicitly."
            ),
        )
    return CandidateDefaults(
        note=f"No candidate defaults for {system!r}; configure paths explicitly."
    )


# --- executable inspection -----------------------------------------------------------------

_ELF_MACHINES = {0x03: "x86", 0x3E: "x86_64", 0xB7: "arm64", 0x28: "arm"}
_MACHO_CPU = {7: "x86", 0x01000007: "x86_64", 12: "arm", 0x0100000C: "arm64"}


@dataclass(frozen=True)
class BinaryFormat:
    kind: str  # elf, mach-o, mach-o-universal, pe, script, unknown, unreadable
    architectures: tuple[str, ...] = ()
    detail: str = ""

    def describe(self) -> str:
        arch = f" [{', '.join(self.architectures)}]" if self.architectures else ""
        detail = f" ({self.detail})" if self.detail else ""
        return f"{self.kind}{arch}{detail}"


def inspect_binary(path: Path) -> BinaryFormat:
    """Identify an executable's container format and architectures from its header."""
    try:
        with path.open("rb") as fh:
            head = fh.read(4096)
    except OSError as exc:
        return BinaryFormat("unreadable", detail=str(exc))
    if head.startswith(b"#!"):
        line = head.split(b"\n", 1)[0].decode("utf-8", "replace")
        return BinaryFormat("script", detail=line)
    if head.startswith(b"\x7fELF") and len(head) >= 20:
        endian = "<" if head[5] == 1 else ">"
        (machine,) = struct.unpack(endian + "H", head[18:20])
        return BinaryFormat("elf", (_ELF_MACHINES.get(machine, f"e_machine={machine:#x}"),))
    if head.startswith(b"MZ"):
        return BinaryFormat("pe")
    magic = head[:4]
    if magic in (b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe") and len(head) >= 8:
        (cpu,) = struct.unpack("<i", head[4:8])
        return BinaryFormat("mach-o", (_MACHO_CPU.get(cpu, f"cputype={cpu:#x}"),))
    if magic == b"\xca\xfe\xba\xbe" and len(head) >= 8:
        (n,) = struct.unpack(">I", head[4:8])
        if 0 < n < 20:  # distinguishes universal binaries from Java class files
            archs = []
            for i in range(n):
                off = 8 + 20 * i
                if off + 4 > len(head):
                    break
                (cpu,) = struct.unpack(">i", head[off : off + 4])
                archs.append(_MACHO_CPU.get(cpu, f"cputype={cpu:#x}"))
            return BinaryFormat("mach-o-universal", tuple(archs))
    return BinaryFormat("unknown")


def native_compatibility_hint(fmt: BinaryFormat, info: PlatformInfo) -> str | None:
    """Explain an evident OS/format mismatch. Never a substitute for an actual native probe."""
    if fmt.kind == "elf" and info.system != "Linux":
        return (
            f"ELF (Linux) executable on {info.system}: it cannot run natively; a vendor wrapper or "
            "other supported launcher may be required. Consult the installed BIOVIA documentation."
        )
    if fmt.kind.startswith("mach-o") and info.system != "Darwin":
        return f"Mach-O executable on {info.system}: not runnable natively."
    if fmt.kind.startswith("mach-o") and info.is_macos:
        machine = "arm64" if info.machine in ("arm64", "aarch64") else info.machine
        if fmt.architectures and machine not in fmt.architectures:
            return (
                f"Executable architectures {list(fmt.architectures)} do not include host "
                f"{machine}; "
                "Rosetta may be required (not installed or enabled automatically)."
            )
    if fmt.kind == "pe" and not info.is_windows:
        return f"Windows PE executable on {info.system}: not runnable natively."
    return None
