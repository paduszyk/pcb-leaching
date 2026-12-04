"""Read COSMOtherm .out files: completion, errors, warnings and per-mixture chemical potentials.

The line formats come from manual Section 4 (Examples 4-1 and 4-2, pp. 269-270) and match the
first native 2026 output (``tests/fixtures/cosmotherm/2026/probe_wat_bp_tzvp``); the error
lines follow Section 4.1 and have not been seen natively yet. The parser is strict about what
it recognizes and reports anything it cannot place instead of guessing. Values are returned in
the units printed next to them.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?"
_ERROR_CODE = re.compile(r"\berror\s*=\s*(\d+)\s*:", re.I)  # "error= 35 :" (manual 4.1)
_ERROR_LINE = re.compile(r"\bERROR\b\s*[:!]")  # manual prints upper-case "ERROR:"
_WARNING_LINE = re.compile(r"\bWARNING\b", re.I)
_MIXTURE = re.compile(r"^\s*Results for mixture\s+(\d+)", re.I)
_TEMPERATURE = re.compile(rf"^\s*Temperature\s*:\s*({_NUM})\s*K", re.I)
_COMPOUND = re.compile(r"^\s*Compound\s*:\s*(\d+)\s*\(([^)]*)\)", re.I)
_MU = re.compile(
    rf"^\s*Chemical potential of the compound in the mixture\s*:\s*({_NUM})\s*(\S+)", re.I
)
_FREE = re.compile(
    rf"^\s*Free energy of molecule in mix \(E_COSMO\+dE\+Mu\)\s*:\s*({_NUM})\s*(\S+)", re.I
)


_PROGRAM = re.compile(r"BIOVIA COSMOtherm\s+(\d+)\s*\(build:\s*([^)]*?)\s*\)")
_CTD_READ = re.compile(r"Reading COSMOtherm parameter file\s+(\S+)\s+from directory\s+(.*?)\s*$")
_CTD_INFO = re.compile(r"^\s*Info:\s*(.*?)\s*$")
_NOTE = re.compile(r"^\s*(Note:.*|No gas phase energy .*)$")


def to_float(text: str) -> float:
    return float(text.replace("D", "E").replace("d", "e"))


@dataclass
class MixtureResult:
    number: int
    temperature_k: float | None = None
    # compound name -> (value, unit)
    mu: dict[str, tuple[float, str]] = field(default_factory=dict)
    free_energy: dict[str, tuple[float, str]] = field(default_factory=dict)


@dataclass
class OutFile:
    path: Path
    error_codes: list[int]
    error_lines: list[str]
    warnings: list[str]
    mixtures: list[MixtureResult]
    unplaced: list[str]  # recognized value lines outside a mixture/compound context
    program: str | None = None  # e.g. "2026"
    build: str | None = None  # e.g. "26.0.0 [b3127fd7c5]"
    ctd_read: str | None = None  # parameter file COSMOtherm says it read
    ctd_info: str | None = None  # the parameter file's own "Info:" header line
    notes: list[str] = field(default_factory=list)

    @property
    def has_error(self) -> bool:
        return bool(self.error_codes or self.error_lines)


def parse_out(path: Path) -> OutFile:
    text = path.read_text(encoding="utf-8", errors="replace")
    codes: list[int] = []
    errors: list[str] = []
    warnings: list[str] = []
    mixtures: list[MixtureResult] = []
    unplaced: list[str] = []
    current: MixtureResult | None = None
    compound: str | None = None
    prov: dict[str, str | None] = {"program": None, "build": None, "ctd": None, "info": None}
    notes: list[str] = []
    for raw in text.splitlines():
        line = raw.rstrip()
        if prov["program"] is None and (m := _PROGRAM.search(line)):
            prov["program"], prov["build"] = m.group(1), m.group(2)
        if prov["ctd"] is None and (m := _CTD_READ.search(line)):
            prov["ctd"] = m.group(1)
            continue
        if prov["ctd"] is not None and prov["info"] is None and (m := _CTD_INFO.match(line)):
            prov["info"] = m.group(1)
            continue
        if m := _NOTE.match(line):
            notes.append(m.group(1).strip())
        if _ERROR_LINE.search(line):
            errors.append(line.strip())
            m = _ERROR_CODE.search(line)
            if m:
                codes.append(int(m.group(1)))
            continue
        if _WARNING_LINE.search(line):
            warnings.append(line.strip())
            continue
        m = _MIXTURE.match(line)
        if m:
            current = MixtureResult(int(m.group(1)))
            mixtures.append(current)
            compound = None
            continue
        if current is None:
            continue
        m = _TEMPERATURE.match(line)
        if m and current.temperature_k is None:
            current.temperature_k = to_float(m.group(1))
            continue
        m = _COMPOUND.match(line)
        if m:
            compound = m.group(2).strip()
            continue
        for rx, target in ((_MU, current.mu), (_FREE, current.free_energy)):
            m = rx.match(line)
            if m:
                if compound is None or compound in target:
                    unplaced.append(line.strip())
                else:
                    target[compound] = (to_float(m.group(1)), m.group(2))
                break
    return OutFile(
        path,
        codes,
        errors,
        warnings,
        mixtures,
        unplaced,
        program=prov["program"],
        build=prov["build"],
        ctd_read=prov["ctd"],
        ctd_info=prov["info"],
        notes=notes,
    )


def parse_error_codes(text: str) -> list[int]:
    """Error codes printed to stdout/stderr ("error= 35 : ERROR: ...", manual Section 4.1)."""
    return [int(m.group(1)) for m in _ERROR_CODE.finditer(text)]
