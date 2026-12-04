"""Generic reader for COSMOtherm .tab table files (spec Section 11.1).

The only documented sample is the binary-mixture table in manual Example 4-3 (p. 271): a
title line, one header line of whitespace-free column labels, then numeric rows. This reader
splits a file into such blocks without assuming fixed line numbers or column positions:

* a *header* is a line whose next line is a data row with the same number of fields;
* the non-blank lines before a header (back to the previous block) are its title;
* data rows continue while the field count matches the header.

Cells are kept as text plus a parsed value. ``NA`` (written with ``notempty``) and blanks are
missing, never zero. Values in square brackets are numbers COSMOtherm flags for review (manual
p. 24, ``nwna``); they are parsed and marked ``flagged``. Fortran ``D`` exponents are
accepted. Lines that fit no block are returned as ``unparsed`` so callers can fail loudly when
required data is missing. This reader has not been checked against a native 2026 .tab file
yet; property adapters must treat its output as unverified until a native fixture exists.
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


@dataclass
class TabBlock:
    title: list[str]
    header: list[str]
    rows: list[list[Cell]]
    first_line: int  # 1-based line number of the header
    last_line: int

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
            if pending_title:
                out.unparsed.extend(pending_title)
                pending_title = []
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
                if len(f2) != len(fields) or not _is_data(f2):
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
