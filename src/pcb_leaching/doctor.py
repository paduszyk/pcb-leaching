"""Installation and environment diagnosis (static; no licensed program is executed).

`located` means the configured files/directories exist with plausible structure. It does NOT
mean the software, license or parameterization works: that requires native smoke tests and
protocol qualification (spec Sections 3.2 and 5.5).
"""

from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Literal

from pcb_leaching import __version__
from pcb_leaching.config import CANDIDATE_CTD, SENSITIVITY_LEVELS, ResolvedValue
from pcb_leaching.platform import PlatformInfo, inspect_binary, native_compatibility_hint
from pcb_leaching.provenance import sha256_file

Status = Literal["ok", "info", "warning", "blocked"]
TURBOMOLE_PROGRAMS = (
    "define",
    "ridft",
    "dscf",
    "rdgrad",
    "grad",
    "jobex",
    "cosmoprep",
    "x2t",
    "t2x",
)
TURBOMOLE_DATA_DIRS = ("basen", "jbasen", "cbasen", "jkbasen", "parameter")
DOC_SUFFIXES = (".pdf", ".html", ".htm", ".chm")
DOC_HINTS = ("manual", "guide", "doc", "tutorial", "reference", "help", "readme")
REPAIR_HINT = (
    "Install or repair the licensed BIOVIA package from official installation media, or set the "
    "path explicitly in config.yaml / via environment variable. Do not use unofficial binaries."
)


@dataclass
class Check:
    group: str
    name: str
    status: Status
    detail: str
    remediation: str = ""


@dataclass
class DoctorReport:
    package_version: str
    platform: dict
    resolved_paths: dict[str, dict]
    checks: list[Check] = field(default_factory=list)
    ctd_files: list[dict] = field(default_factory=list)
    documentation: list[str] = field(default_factory=list)
    native_reference_inputs: list[str] = field(default_factory=list)
    gate: dict[str, str] = field(default_factory=dict)

    def add(
        self, group: str, name: str, status: Status, detail: str, remediation: str = ""
    ) -> Check:
        check = Check(group, name, status, detail, remediation)
        self.checks.append(check)
        return check

    @property
    def blocked(self) -> bool:
        return any(c.status == "blocked" for c in self.checks)

    def to_dict(self) -> dict:
        return asdict(self)


def _is_executable(path: Path) -> bool:
    return os.name == "nt" or os.access(path, os.X_OK)


def _tool_version(name: str) -> str | None:
    exe = shutil.which(name)
    if exe is None:
        return None
    try:
        out = subprocess.run(
            [exe, "--version"], capture_output=True, text=True, timeout=10, check=False
        )
    except (OSError, subprocess.SubprocessError):
        return f"{exe} (version query failed)"
    return (out.stdout or out.stderr).strip().splitlines()[0] if (out.stdout or out.stderr) else exe


def _walk_limited(root: Path, max_depth: int):
    root_depth = len(root.parts)
    for dirpath, dirnames, filenames in os.walk(root, onerror=lambda _e: None):
        here = Path(dirpath)
        if len(here.parts) - root_depth >= max_depth:
            dirnames[:] = []
        dirnames[:] = [
            d for d in dirnames if d.lower() not in ("licensefiles", "license", "licenses")
        ]
        for name in filenames:
            yield here / name


def _check_environment(rep: DoctorReport, info: PlatformInfo) -> None:
    rep.add("environment", "os", "info", f"{info.system} {info.release} ({info.machine})")
    rep.add("environment", "python", "info", f"{info.python_version} at {info.python_executable}")
    rep.add("environment", "package", "info", f"pcb-leaching {__version__}")
    uv = _tool_version("uv")
    rep.add(
        "environment",
        "uv",
        "info" if uv else "warning",
        uv or "uv not found on PATH",
        "" if uv else "Install uv: https://docs.astral.sh/uv/getting-started/installation/",
    )


def _check_turbomole(
    rep: DoctorReport, paths: dict[str, ResolvedValue], info: PlatformInfo
) -> bool:
    g = "turbomole"
    root = paths["turbomole_root"].value
    if root is None:
        rep.add(g, "root", "blocked", "TURBOMOLE root not configured", REPAIR_HINT)
        return False
    if not root.is_dir():
        rep.add(g, "root", "blocked", f"not a directory: {root}", REPAIR_HINT)
        return False
    rep.add(g, "root", "ok", str(root))
    scripts = root / "scripts"
    sysname = scripts / "sysname"
    rep.add(
        g,
        "scripts",
        "ok" if scripts.is_dir() else "warning",
        f"{scripts} {'found' if scripts.is_dir() else 'missing'}; "
        f"sysname {'found' if sysname.is_file() else 'missing'}",
    )
    bin_root = root / "bin"
    arch_dirs = sorted(p for p in bin_root.iterdir() if p.is_dir()) if bin_root.is_dir() else []
    if not arch_dirs:
        rep.add(
            g, "binaries", "blocked", f"no architecture directories under {bin_root}", REPAIR_HINT
        )
        located = False
    else:
        located = True
        for arch in arch_dirs:
            found = [
                p for p in TURBOMOLE_PROGRAMS if (arch / p).is_file() or (scripts / p).is_file()
            ]
            missing = [p for p in TURBOMOLE_PROGRAMS if p not in found]
            status: Status = "ok" if {"define", "ridft", "jobex"} <= set(found) else "warning"
            rep.add(
                g,
                f"bin/{arch.name}",
                status,
                f"found: {', '.join(found) or 'none'}"
                + (f"; missing: {', '.join(missing)}" if missing else ""),
            )
        rep.add(
            g,
            "architecture",
            "info",
            f"bin subdirectories: {', '.join(a.name for a in arch_dirs)}. "
            "The active one is selected by "
            "$TURBODIR/scripts/sysname, which doctor does not execute.",
        )
    data = [d for d in TURBOMOLE_DATA_DIRS if (root / d).is_dir()]
    rep.add(
        g,
        "basis_data",
        "ok" if "basen" in data else "warning",
        f"data directories present: {', '.join(data) or 'none'} "
        "(element/ECP coverage not yet audited)",
    )
    calc = paths["turbomole_calculate"].value
    if calc is None:
        rep.add(
            g,
            "calculate_driver",
            "warning",
            "calculate driver not configured",
            "Set software.turbomole.calculate if the native driver backend is to be used.",
        )
    elif not calc.is_file():
        rep.add(g, "calculate_driver", "warning", f"not found: {calc}", REPAIR_HINT)
    else:
        fmt = inspect_binary(calc)
        hint = native_compatibility_hint(fmt, info)
        status = "warning" if hint or not _is_executable(calc) else "ok"
        rep.add(
            g,
            "calculate_driver",
            status,
            f"{calc}: {fmt.describe()}; executable={_is_executable(calc)}"
            + (f". {hint}" if hint else ""),
            "Driver revision (candidate 2526) and usage must be read from the local driver "
            "documentation.",
        )
    rep.add(
        g,
        "license",
        "info",
        "TURBOMOLE license configuration not verified (requires a native smoke test).",
    )
    return located


def _check_cosmotherm(
    rep: DoctorReport, paths: dict[str, ResolvedValue], info: PlatformInfo
) -> bool:
    g = "cosmotherm"
    located = True
    exe = paths["cosmotherm_executable"].value
    if exe is None or not exe.is_file():
        rep.add(
            g,
            "executable",
            "blocked",
            f"not found: {exe}" if exe else "not configured",
            REPAIR_HINT,
        )
        located = False
    else:
        fmt = inspect_binary(exe)
        hint = native_compatibility_hint(fmt, info)
        status: Status = "warning" if hint or not _is_executable(exe) else "ok"
        rep.add(
            g,
            "executable",
            status,
            f"{exe}: {fmt.describe()}; executable={_is_executable(exe)}"
            + (f". {hint}" if hint else ""),
        )
    ctdir = paths["cosmotherm_parameter_directory"].value
    if ctdir is None or not ctdir.is_dir():
        rep.add(
            g,
            "parameter_directory",
            "blocked",
            f"not found: {ctdir}" if ctdir else "not configured",
            REPAIR_HINT,
        )
        located = False
    else:
        all_ctd = sorted(p.name for p in ctdir.glob("*.ctd"))
        rep.add(g, "parameter_directory", "ok", f"{ctdir} ({len(all_ctd)} .ctd files)")
        for level, name in CANDIDATE_CTD.items():
            if level in SENSITIVITY_LEVELS:
                continue  # shares the BP_TZVP parameter file; reported once
            path = ctdir / name
            if path.is_file():
                digest = sha256_file(path)
                rep.ctd_files.append(
                    {"level": level, "file": name, "bytes": path.stat().st_size, "sha256": digest}
                )
                rep.add(g, f"ctd/{level}", "ok", f"{name} present (sha256 {digest[:16]}...)")
            else:
                similar = [n for n in all_ctd if n.upper().startswith(level.upper())]
                rep.add(
                    g,
                    f"ctd/{level}",
                    "blocked",
                    f"{name} not found"
                    + (f"; similar files: {', '.join(similar)}" if similar else ""),
                    "No silent substitution: confirm the installed CTD name and update the level "
                    "configuration.",
                )
    lic = paths["cosmotherm_license_directory"].value
    if lic is None or not lic.is_dir():
        rep.add(
            g,
            "license_directory",
            "blocked",
            f"not found: {lic}" if lic else "not configured",
            REPAIR_HINT,
        )
        located = False
    else:
        n = sum(1 for _ in lic.iterdir())
        rep.add(
            g,
            "license_directory",
            "ok" if n else "warning",
            f"{lic} exists ({n} entries; contents not read)",
        )
    return located


def _discover_docs(rep: DoctorReport, paths: dict[str, ResolvedValue], max_items: int = 60) -> None:
    roots: list[Path] = []
    tm = paths["turbomole_root"].value
    if tm is not None and tm.is_dir():
        roots.append(tm.parent)
    ct = paths["cosmotherm_parameter_directory"].value
    if ct is not None and ct.is_dir():
        roots.append(ct.parent.parent)
    seen: set[Path] = set()
    for root in roots:
        if root in seen:
            continue
        seen.add(root)
        for path in _walk_limited(root, max_depth=5):
            low = path.name.lower()
            if path.suffix.lower() in DOC_SUFFIXES and any(h in low for h in DOC_HINTS):
                if len(rep.documentation) < max_items:
                    rep.documentation.append(str(path))
            elif path.suffix.lower() == ".inp" and len(rep.native_reference_inputs) < max_items:
                rep.native_reference_inputs.append(str(path))
    if roots:
        rep.add(
            "documentation",
            "manuals",
            "ok" if rep.documentation else "warning",
            f"{len(rep.documentation)} candidate manual/help files found",
        )
        rep.add(
            "documentation",
            "native_inputs",
            "info",
            f"{len(rep.native_reference_inputs)} COSMOtherm-style .inp files found "
            "(examples/templates)",
        )


def run_doctor(paths: dict[str, ResolvedValue], info: PlatformInfo) -> DoctorReport:
    rep = DoctorReport(
        package_version=__version__,
        platform=asdict(info),
        resolved_paths={
            k: {"value": str(v.value) if v.value else None, "source": v.source}
            for k, v in paths.items()
        },
    )
    _check_environment(rep, info)
    tm = _check_turbomole(rep, paths, info)
    ct = _check_cosmotherm(rep, paths, info)
    _discover_docs(rep, paths)
    rep.gate = {
        "turbomole": "located" if tm else "blocked",
        "cosmotherm": "located" if ct else "blocked",
        "native_smoke_tests": "not run (no licensed program is executed by doctor)",
        "protocol_qualification": "unverified (spec Section 5.5)",
    }
    return rep
