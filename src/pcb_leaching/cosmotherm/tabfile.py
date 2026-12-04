"""Generic reader for COSMOtherm .tab table files (spec Section 11.1).

Layout, as documented in manual Example 4-3 (p. 271) and seen in the first native 2026 output
(``tests/fixtures/cosmotherm/2026/probe_wat_bp_tzvp``): preamble lines such as
``Property  job 1 : Mixture - compound properties ;``, ``Settings  job 1 : T= 298.15 K ;`` and
``Units  job 1 : Energies in kJ/mol ; ...``, a blank line, one header line of whitespace-free
column labels, then rows. This reader splits a file into such blocks without assuming fixed
line numbers or column positions:

* a *header* is a line whose next line is a data row with the same number of fields;
* the non-blank lines before a header (back to the previous block) are its title, and
  ``key [job N] : value ;`` title lines are available as ``meta``;
* data rows continue while the field count matches the header.

Cells are kept as text plus a parsed value. ``NA`` (written with ``notempty``) and blanks are
missing, never zero. Values in square brackets are numbers COSMOtherm flags for review (manual
p. 24, ``nwna``); they are parsed and marked ``flagged``. Fortran ``D`` exponents are
accepted. Lines that fit no block are returned as ``unparsed`` so callers can fail loudly when
required data is missing. Only the compound-property (``ctab``) and sigma-profile tables have
been seen natively so far; other tables stay unverified until a native fixture exists.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

_NUMBER = re.compile(r"^[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?$")
_MISSING = {"NA", "N/A", "*", "-"}


@dataclass(frozen=True)
class Cell:
    text: str
    value: float | None
    flagged: bool = False

    @property
    def is_number(self) -> bool:
        return self.value is not None


def parse_cell(text: str) -> Cell:
    t = text.strip()
    flagged = len(t) > 2 and t[0] == "[" and t[-1] == "]"
    core = t[1:-1] if flagged else t
    if core.upper() in _MISSING or core == "":
        return Cell(t, None, flagged)
    if _NUMBER.match(core):
        v = float(core.replace("D", "E").replace("d", "e"))
        return Cell(t, v if math.isfinite(v) else None, flagged)
    if core.lower() in ("nan", "inf", "-inf", "+inf", "infinity", "-infinity"):
        return Cell(t, None, flagged)
    return Cell(t, None, flagged)


_META = re.compile(r"^\s*([A-Za-z][A-Za-z ]*?)\s*(?:job\s+(\d+)|mu\(\d+\))?\s*:\s*(.*?)\s*;?\s*$")


@dataclass
class TabBlock:
    title: list[str]
    header: list[str]
    rows: list[list[Cell]]
    first_line: int  # 1-based line number of the header
    last_line: int

    @property
    def meta(self) -> dict[str, str]:
        """Native preamble lines ("Property  job 1 : ... ;") as {key: text}; key lower case."""
        out: dict[str, str] = {}
        for t in self.title:
            m = _META.match(t)
            if m:
                out[m.group(1).strip().lower()] = m.group(3).strip()
        return out

    @property
    def job_index(self) -> int | None:
        """The mixture/job number in "Property  job N : ..." (native ctab tables)."""
        for t in self.title:
            m = _META.match(t)
            if m and m.group(2):
                return int(m.group(2))
        return None

    def column(self, label: str) -> int:
        matches = [i for i, h in enumerate(self.header) if h == label]
        if len(matches) != 1:
            raise KeyError(f"column {label!r} found {len(matches)} times in {self.header}")
        return matches[0]

    def records(self) -> list[dict[str, Cell]]:
        if len(set(self.header)) != len(self.header):
            raise KeyError(f"repeated column labels in {self.header}")
        return [dict(zip(self.header, r, strict=True)) for r in self.rows]


@dataclass
class TabFile:
    path: Path
    blocks: list[TabBlock] = field(default_factory=list)
    unparsed: list[tuple[int, str]] = field(default_factory=list)


def _is_data(fields: list[str]) -> bool:
    """A data row has at least one numeric cell and starts with a number or a short label."""
    cells = [parse_cell(f) for f in fields]
    return any(c.is_number for c in cells)


def parse_tab(path: Path) -> TabFile:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    out = TabFile(path)
    pending_title: list[tuple[int, str]] = []
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i]
        fields = line.split()
        if not fields:
            # Native ctab tables put a blank line between the preamble and the header
            # (fixture probe_wat_bp_tzvp), so a blank line does not end a pending title.
            i += 1
            continue
        if _META.match(line) and ":" in line:
            # Preamble lines ("Settings  job 1 : T= 298.15 K ; ...") carry numbers and could
            # look like a header/data pair; they are always titles.
            pending_title.append((i + 1, line))
            i += 1
            continue
        nxt = lines[i + 1].split() if i + 1 < n else []
        header_like = not _is_data(fields) or not all(parse_cell(f).is_number for f in fields)
        if (
            nxt
            and len(nxt) == len(fields)
            and header_like
            and _is_data(nxt)
            and sum(parse_cell(f).is_number for f in fields) < len(fields)
        ):
            rows: list[list[Cell]] = []
            j = i + 1
            while j < n:
                f2 = lines[j].split()
                if len(f2) != len(fields) or not _is_data(f2) or ":" in lines[j]:
                    break
                rows.append([parse_cell(x) for x in f2])
                j += 1
            out.blocks.append(
                TabBlock(
                    title=[t for _, t in pending_title],
                    header=fields,
                    rows=rows,
                    first_line=i + 1,
                    last_line=j,
                )
            )
            pending_title = []
            i = j
            continue
        pending_title.append((i + 1, line))
        i += 1
    out.unparsed.extend(pending_title)
    return out
