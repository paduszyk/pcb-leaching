"""Element data, formula parsing and simple composition arithmetic."""

from __future__ import annotations

import csv
import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources

from pcb_leaching.errors import DefinitionError

ElementCounts = dict[str, int]

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")


@dataclass(frozen=True)
class Element:
    symbol: str
    atomic_number: int
    atomic_weight: float  # g/mol
    source: str


@lru_cache(maxsize=1)
def element_table() -> dict[str, Element]:
    """Load the versioned atomic-weight table shipped with the package."""
    text = (
        resources.files("pcb_leaching.definitions")
        .joinpath("atomic_weights.csv")
        .read_text("utf-8")
    )
    table: dict[str, Element] = {}
    for row in csv.DictReader(text.splitlines()):
        table[row["symbol"]] = Element(
            symbol=row["symbol"],
            atomic_number=int(row["atomic_number"]),
            atomic_weight=float(row["atomic_weight_g_mol"]),
            source=row["source"],
        )
    return table


def parse_formula(formula: str) -> ElementCounts:
    """Parse a flat formula such as ``C5H14NO`` (no parentheses) into element counts."""
    if not formula or _TOKEN.sub("", formula):
        raise DefinitionError(f"Unsupported or malformed formula: {formula!r}")
    counts: ElementCounts = {}
    for symbol, n in _TOKEN.findall(formula):
        counts[symbol] = counts.get(symbol, 0) + (int(n) if n else 1)
    return counts


def parse_counts(text: str) -> dict[str, int]:
    """Parse ``key:int;key:int`` fields used in the curated CSV files."""
    result: dict[str, int] = {}
    if not text.strip():
        return result
    for part in text.split(";"):
        key, sep, value = part.partition(":")
        key = key.strip()
        if not sep or not key:
            raise DefinitionError(f"Malformed count field {text!r}")
        try:
            n = int(value)
        except ValueError as exc:
            raise DefinitionError(f"Non-integer count in {text!r}") from exc
        if key in result:
            raise DefinitionError(f"Duplicate key {key!r} in {text!r}")
        result[key] = n
    return result


def add_counts(*items: tuple[Mapping[str, int], int]) -> ElementCounts:
    """Return ``sum(coefficient * counts)`` with zero entries removed."""
    total: ElementCounts = {}
    for counts, coefficient in items:
        for symbol, n in counts.items():
            total[symbol] = total.get(symbol, 0) + coefficient * n
    return {k: v for k, v in total.items() if v != 0}


def hill_formula(counts: Mapping[str, int]) -> str:
    """Hill-system formula string."""
    keys = [k for k, v in counts.items() if v]
    if "C" in keys:
        order = (
            ["C"] + (["H"] if "H" in keys else []) + sorted(k for k in keys if k not in ("C", "H"))
        )
    else:
        order = sorted(keys)
    return "".join(f"{k}{counts[k] if counts[k] != 1 else ''}" for k in order)


def molar_mass(counts: Mapping[str, int]) -> float:
    """Molar mass in g/mol from the versioned atomic-weight table (electron mass neglected)."""
    table = element_table()
    missing = sorted(set(counts) - set(table))
    if missing:
        raise DefinitionError(f"No atomic weight for element(s): {', '.join(missing)}")
    return sum(table[s].atomic_weight * n for s, n in counts.items())


def electron_count(counts: Mapping[str, int], charge: int) -> int:
    """All-electron count (before any ECP core removal)."""
    table = element_table()
    missing = sorted(set(counts) - set(table))
    if missing:
        raise DefinitionError(f"No atomic number for element(s): {', '.join(missing)}")
    return sum(table[s].atomic_number * n for s, n in counts.items()) - charge


def multiplicity_parity_ok(n_electrons: int, multiplicity: int) -> bool:
    """A multiplicity 2S+1 requires (2S) unpaired electrons of the same parity as N."""
    if multiplicity < 1:
        return False
    unpaired = multiplicity - 1
    return unpaired <= n_electrons and (n_electrons - unpaired) % 2 == 0


def format_counts(counts: Iterable[tuple[str, int]]) -> str:
    return ";".join(f"{k}:{v}" for k, v in counts)
