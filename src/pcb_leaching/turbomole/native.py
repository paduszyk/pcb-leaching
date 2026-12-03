"""Readers and writers for native TURBOMOLE text formats.

Only formats observed in native outputs of the reference installation are handled: data-group
files (``control``, ``basis``, ``auxbasis``, ``coord``, ``energy``), ``$atoms``,
``$cosmo_atoms`` and the occupation groups. Parsing is strict where a value is needed for
validation and keeps the raw text otherwise. This module uses the standard library only.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from pcb_leaching.errors import PcbLeachingError

# CODATA 2018 Bohr radius in angstrom (TURBOMOLE coord files are in bohr).
BOHR_ANGSTROM = 0.529177210903


class NativeFormatError(PcbLeachingError):
    """A native file is malformed or lacks a required section."""


# --- data groups -----------------------------------------------------------------------------


@dataclass(frozen=True)
class DataGroup:
    name: str  # without "$", e.g. "cosmo"
    args: str  # text after the name on the same line
    body: tuple[str, ...]  # following lines up to the next "$" line (comments kept)


_GROUP = re.compile(r"^\$(\S+)\s*(.*)$")


def parse_datagroups(text: str) -> list[DataGroup]:
    """Split a data-group file into groups, in file order. ``$end`` terminates parsing."""
    groups: list[DataGroup] = []
    name: str | None = None
    args = ""
    body: list[str] = []
    for raw in text.splitlines():
        line = raw.rstrip()
        m = _GROUP.match(line)
        if m:
            if name is not None:
                groups.append(DataGroup(name, args, tuple(body)))
            if m.group(1) == "end":
                name = None
                break
            name, args, body = m.group(1), m.group(2).strip(), []
        elif name is not None:
            body.append(line)
    if name is not None:
        groups.append(DataGroup(name, args, tuple(body)))
    return groups


def group_map(groups: list[DataGroup]) -> dict[str, DataGroup]:
    """Last occurrence wins (as for TURBOMOLE modules reading ``control``)."""
    return {g.name: g for g in groups}


def _data_lines(body: tuple[str, ...]) -> list[str]:
    return [ln for ln in body if ln.strip() and not ln.lstrip().startswith("#")]


def group_settings(group: DataGroup) -> dict[str, str]:
    """``key=value`` and bare-flag settings in a group's args and body (e.g. ``$cosmo``)."""
    out: dict[str, str] = {}
    for line in [group.args, *_data_lines(group.body)]:
        for token in re.findall(r"\S+\s*=\s*\S+|\S+", line):
            if "=" in token:
                k, _, v = token.partition("=")
                out[k.strip()] = v.strip()
            else:
                out[token] = ""
    return out


# --- coord -----------------------------------------------------------------------------------


@dataclass(frozen=True)
class Atom:
    element: str  # capitalized symbol, e.g. "Cu"
    x: float  # angstrom
    y: float
    z: float

    @property
    def xyz(self) -> tuple[float, float, float]:
        return (self.x, self.y, self.z)


def _symbol(token: str) -> str:
    token = token.strip()
    return token[:1].upper() + token[1:].lower()


def parse_coord(text: str) -> list[Atom]:
    """Atoms from a ``$coord`` group (bohr) converted to angstrom."""
    groups = group_map(parse_datagroups(text))
    if "coord" not in groups:
        raise NativeFormatError("no $coord data group")
    if groups["coord"].args and "file=" in groups["coord"].args:
        raise NativeFormatError("$coord refers to an external file; read that file instead")
    atoms = []
    for line in _data_lines(groups["coord"].body):
        parts = line.split()
        if len(parts) < 4:
            raise NativeFormatError(f"malformed $coord line: {line!r}")
        try:
            x, y, z = (
                float(v.replace("D", "E").replace("d", "e")) * BOHR_ANGSTROM for v in parts[:3]
            )
        except ValueError as exc:
            raise NativeFormatError(f"non-numeric $coord line: {line!r}") from exc
        atoms.append(Atom(_symbol(parts[3]), x, y, z))
    if not atoms:
        raise NativeFormatError("empty $coord group")
    return atoms


def write_coord(atoms: list[Atom]) -> str:
    lines = ["$coord"]
    for a in atoms:
        lines.append(
            f"{a.x / BOHR_ANGSTROM:20.14f}  {a.y / BOHR_ANGSTROM:20.14f}  "
            f"{a.z / BOHR_ANGSTROM:20.14f}      {a.element.lower()}"
        )
    lines.append("$end")
    return "\n".join(lines) + "\n"


# --- $atoms and $cosmo_atoms -------------------------------------------------------------------


def parse_atom_list(spec: str) -> list[int]:
    """``1-3,5`` -> [1, 2, 3, 5] (1-based)."""
    out: list[int] = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        a, sep, b = part.partition("-")
        out.extend(range(int(a), int(b) + 1) if sep else [int(a)])
    return out


def _continued_entries(body: tuple[str, ...]) -> list[str]:
    """Join backslash-continued lines into one entry per element block."""
    entries: list[str] = []
    current = ""
    for line in _data_lines(body):
        stripped = line.strip()
        cont = stripped.endswith("\\")
        stripped = stripped.rstrip("\\").strip()
        current = f"{current} {stripped}".strip()
        if not cont:
            entries.append(current)
            current = ""
    if current:
        entries.append(current)
    return entries


@dataclass(frozen=True)
class AtomAssignment:
    element: str
    atoms: tuple[int, ...]
    settings: dict[str, str] = field(default_factory=dict)  # basis/jbas/ecp/radius -> value


_ASSIGN = re.compile(r"(\w+)\s*=\s*(.+?)(?=\s+\w+\s*=|$)")


def parse_atom_assignments(group: DataGroup) -> list[AtomAssignment]:
    """Parse ``$atoms`` or ``$cosmo_atoms`` entries such as ``cu 1 basis = cu def-TZVP``."""
    result = []
    for entry in _continued_entries(group.body):
        m = re.match(r"^([A-Za-z]{1,2})\s+([\d,\-\s]+?)(?:\s+(?=\w+\s*=)|$)(.*)$", entry)
        if not m:
            raise NativeFormatError(f"malformed ${group.name} entry: {entry!r}")
        settings = {k: " ".join(v.split()) for k, v in _ASSIGN.findall(m.group(3))}
        result.append(
            AtomAssignment(
                _symbol(m.group(1)), tuple(parse_atom_list(m.group(2).replace(" ", ""))), settings
            )
        )
    return result


# --- basis / auxbasis / ecp libraries --------------------------------------------------------


@dataclass(frozen=True)
class BasisBlock:
    kind: str  # "basis", "jbas" or "ecp"
    element: str
    name: str  # e.g. "def-TZVP", "def2-ecp"
    body: str  # exact text between the "*" delimiters, newline-terminated

    @property
    def ncore(self) -> int | None:
        if self.kind != "ecp":
            return None
        m = re.search(r"ncore\s*=\s*(\d+)", self.body)
        if not m:
            raise NativeFormatError(f"ECP block {self.element} {self.name} has no ncore")
        return int(m.group(1))


def parse_basis_file(text: str) -> list[BasisBlock]:
    """All blocks of ``$basis``, ``$jbas``, ``$ecp`` (and ``$cbas``) groups in a file."""
    blocks: list[BasisBlock] = []
    for group in parse_datagroups(text):
        if group.name not in ("basis", "jbas", "ecp", "cbas", "jkbas"):
            continue
        lines = list(group.body)
        i = 0
        while i < len(lines):
            if lines[i].strip() != "*":
                if lines[i].strip():
                    raise NativeFormatError(
                        f"${group.name}: expected '*' delimiter, got {lines[i]!r}"
                    )
                i += 1
                continue
            if i + 2 >= len(lines) or lines[i + 2].strip() != "*":
                break  # trailing delimiter
            header = lines[i + 1].split()
            if len(header) < 2:
                raise NativeFormatError(f"${group.name}: malformed block header {lines[i + 1]!r}")
            j = i + 3
            body: list[str] = []
            while j < len(lines) and lines[j].strip() != "*":
                body.append(lines[j])
                j += 1
            blocks.append(
                BasisBlock(group.name, _symbol(header[0]), header[1], "\n".join(body) + "\n")
            )
            i = j
    return blocks


def write_basis_file(group: str, blocks: list[BasisBlock]) -> str:
    out = [f"${group}"]
    for b in blocks:
        out += ["*", f"{b.element.lower()} {b.name}", "*", b.body.rstrip("\n")]
    out += ["*", "$end"]
    return "\n".join(out) + "\n"


# --- post-run control content ----------------------------------------------------------------


@dataclass(frozen=True)
class Occupation:
    scheme: str  # "closed", "uhf" or "none"
    closed: int | None = None  # number of doubly occupied orbitals
    alpha: int | None = None
    beta: int | None = None

    @property
    def electrons(self) -> int | None:
        if self.scheme == "closed" and self.closed is not None:
            return 2 * self.closed
        if self.scheme == "uhf" and self.alpha is not None and self.beta is not None:
            return self.alpha + self.beta
        return None

    @property
    def multiplicity(self) -> int | None:
        if self.scheme == "closed":
            return 1
        if self.scheme == "uhf" and self.alpha is not None and self.beta is not None:
            return self.alpha - self.beta + 1
        return None


def _shell_count(group: DataGroup | None) -> int | None:
    """Total orbitals in a C1 ``$xxx shells`` group: ``a 1-14 ( 1 )``."""
    if group is None:
        return None
    total = 0
    for line in _data_lines(group.body):
        m = re.match(r"^\s*(\S+)\s+([\d,\-]+)\s*\(\s*[\d.]+\s*\)", line)
        if not m:
            raise NativeFormatError(f"malformed shells line {line!r}")
        total += len(parse_atom_list(m.group(2)))
    return total


def read_occupation(control: list[DataGroup]) -> Occupation:
    # "$alpha shells" is parsed as name "alpha" with args "shells".
    by_key = {f"{g.name} {g.args}".strip(): g for g in control}
    if "closed shells" in by_key:
        return Occupation("closed", closed=_shell_count(by_key["closed shells"]))
    if "uhf" in by_key or "alpha shells" in by_key:
        return Occupation(
            "uhf",
            alpha=_shell_count(by_key.get("alpha shells")),
            beta=_shell_count(by_key.get("beta shells")) or 0,
        )
    return Occupation("none")


def _first_float(text: str) -> float | None:
    m = re.search(r"[-+]?\d+\.\d*(?:[EeDd][-+]?\d+)?", text)
    return float(m.group(0).replace("D", "E").replace("d", "e")) if m else None


@dataclass(frozen=True)
class ControlSummary:
    groups: list[DataGroup]
    title: str | None
    charge_from_ridft: float | None
    ssquare: float | None
    occupation: Occupation
    last_energy: float | None  # hartree, last line of $energy
    eht_charge: float | None

    @property
    def keys(self) -> set[str]:
        return {g.name for g in self.groups}


def summarize_control(text: str) -> ControlSummary:
    groups = parse_datagroups(text)
    gm = group_map(groups)
    by_key = {f"{g.name} {g.args}".strip(): g for g in groups}

    def from_ridft(key: str) -> float | None:
        g = by_key.get(f"{key} from ridft")
        return _first_float(" ".join(_data_lines(g.body))) if g else None

    energy = None
    if "energy" in gm:
        rows = [ln.split() for ln in _data_lines(gm["energy"].body)]
        rows = [r for r in rows if len(r) >= 2 and r[0].isdigit()]
        if rows:
            energy = float(rows[-1][1].replace("D", "E"))
    eht = gm.get("eht")
    eht_charge = None
    if eht is not None:
        m = re.search(r"charge\s*=\s*([-+]?\d+(?:\.\d*)?)", eht.args)
        eht_charge = float(m.group(1)) if m else None
    return ControlSummary(
        groups=groups,
        title=gm["title"].args if "title" in gm else None,
        charge_from_ridft=from_ridft("charge"),
        ssquare=from_ridft("ssquare"),
        occupation=read_occupation(groups),
        last_energy=energy,
        eht_charge=eht_charge,
    )


# --- job status files and program output -----------------------------------------------------

RIDFT_DONE = "ridft : all done"
SCF_CONVERGED = re.compile(r"convergence criteria satisfied after\s+(\d+)\s+iterations")
TOTAL_ENERGY = re.compile(r"\|\s*total energy\s*=\s*([-+]?\d+\.\d+)\s*\|")
NOT_CONVERGED_SCF = "your energy calculation did not converge"


@dataclass(frozen=True)
class ProgramOutput:
    finished: bool  # "ridft : all done"
    ended_normally: bool | None
    scf_converged: bool
    scf_iterations: int | None
    total_energy: float | None  # hartree, last reported
    errors: tuple[str, ...]


def summarize_ridft_output(text: str) -> ProgramOutput:
    conv = SCF_CONVERGED.findall(text)
    energies = TOTAL_ENERGY.findall(text)
    errors = []
    for marker in (
        "ended abnormally",
        "Assignment of occupation numbers failed",
        NOT_CONVERGED_SCF,
        "ATTENTION: ridft did not converge",
    ):
        if marker in text:
            errors.append(marker)
    ended = None
    if "ended normally" in text:
        ended = True
    if "ended abnormally" in text:
        ended = False
    return ProgramOutput(
        finished=RIDFT_DONE in text,
        ended_normally=ended,
        scf_converged=bool(conv),
        scf_iterations=int(conv[-1]) if conv else None,
        total_energy=float(energies[-1]) if energies else None,
        errors=tuple(errors),
    )


def read_convergence_file(text: str) -> bool | None:
    """``converged``/``not.converged`` written by jobex: True, False or None if unknown."""
    if "$convergence reached" in text:
        return True
    if "$convergence not reached" in text:
        return False
    return None


JOBEX_CALL = re.compile(r"jobex WAS CALLED AS:\s*(.+)")
LOAD_MODULES = re.compile(r"LOAD MODULES WILL BE TAKEN FROM DIRECTORY\s+(\S+)")


def parse_job_start(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    m = JOBEX_CALL.search(text)
    if m:
        out["jobex_call"] = " ".join(m.group(1).split())
    m = LOAD_MODULES.search(text)
    if m:
        out["module_directory"] = m.group(1)
    return out
