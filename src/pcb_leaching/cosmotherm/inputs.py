"""Deterministic COSMOtherm 2026 input files (spec Section 8.1).

The layout follows manual Section 2: one or two global command lines, one title line, one
line per compound, then one line per temperature/mixture calculation. COSMOtherm silently
ignores unknown commands, so every keyword is checked against the protocol registry before a
file is written. Paths are always quoted; characters that the input syntax gives a meaning
(``#`` comment, ``"`` quote, braces) are refused in paths and names.
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

from pcb_leaching.cosmotherm.registry import CosmothermRegistry
from pcb_leaching.errors import ConfigError

_NAME = re.compile(r"^[a-z][a-z0-9_]{0,39}$")
_FORBIDDEN_IN_PATH = set('"#{}\n\r\t')
_FLOAT_FMT = "{:.12g}"


def quote_path(path: Path | str) -> str:
    text = Path(path).as_posix()
    bad = sorted(c for c in set(text) if c in _FORBIDDEN_IN_PATH)
    if bad:
        raise ConfigError(f"path {text!r} contains characters COSMOtherm input cannot carry: {bad}")
    return f'"{text}"'


def fmt_float(value: float) -> str:
    if value != value or value in (float("inf"), float("-inf")):
        raise ConfigError(f"non-finite number {value!r} in COSMOtherm input")
    text = _FLOAT_FMT.format(value)
    return text if any(c in text for c in ".e") else text + ".0"


@dataclass(frozen=True)
class Option:
    key: str
    value: str | None = None  # already rendered; None for a bare flag

    def render(self) -> str:
        return self.key if self.value is None else f"{self.key}={self.value}"


def braces(items: Sequence[str]) -> str:
    return "{" + " ".join(items) + "}"


@dataclass(frozen=True)
class CompoundLine:
    name: str
    cosmo_file: Path
    # Several files: one native conformer block (manual 2.2.1.3), "[" ending the first line
    # (which carries comp=) and "]" ending the last; COSMOtherm weights the conformers.
    conformers: tuple[Path, ...] = ()

    def lines(self) -> list[tuple[list[Option], str]]:
        """Option list and conformer-block marker ("", "[" or "]") for each input line."""
        opts = self.options()
        if not self.conformers:
            return [(opts, "")]
        if len(self.conformers) < 2:
            raise ConfigError(f"conformer block {self.name!r} needs at least two files")
        last = len(self.conformers) - 1
        out = []
        for i, p in enumerate(self.conformers):
            o = [Option("f", quote_path(p.name)), Option("fdir", quote_path(p.parent))]
            if i == 0:
                o.append(Option("comp", self.name))
            out.append((o, "[" if i == 0 else "]" if i == last else ""))
        return out

    def options(self) -> list[Option]:
        if not _NAME.match(self.name):
            raise ConfigError(f"compound name {self.name!r} is not a canonical lowercase ID")
        return [
            Option("f", quote_path(self.cosmo_file.name)),
            Option("fdir", quote_path(self.cosmo_file.parent)),
            Option("comp", self.name),
        ]


@dataclass(frozen=True)
class MixtureLine:
    options: tuple[Option, ...]
    comment: str = ""


@dataclass
class InputDeck:
    ctd: str
    parameter_directory: Path
    license_directory: Path
    title: str
    compounds: list[CompoundLine]
    mixtures: list[MixtureLine]
    global_flags: list[str] = field(default_factory=list)

    def index(self, name: str) -> int:
        for i, c in enumerate(self.compounds, start=1):
            if c.name == name:
                return i
        raise ConfigError(f"compound {name!r} not in the input")

    def render(self, registry: CosmothermRegistry) -> str:
        names = [c.name for c in self.compounds]
        if len(set(names)) != len(names):
            raise ConfigError(f"duplicate compound names in COSMOtherm input: {names}")
        if not self.compounds:
            raise ConfigError("COSMOtherm input without compounds")
        if not re.fullmatch(r"[A-Za-z0-9_.-]+\.ctd", self.ctd):
            raise ConfigError(f"unexpected parameter file name {self.ctd!r}")
        line1 = [
            Option("ctd", self.ctd),
            Option("cdir", quote_path(self.parameter_directory)),
            Option("ldir", quote_path(self.license_directory)),
        ]
        line2 = [Option("unit", "SI"), Option("wtln"), Option("notempty")]
        line2 += [Option(f) for f in self.global_flags]
        _check(registry, "global", [*line1, *line2])
        title = re.sub(r"[#@\r\n]", " ", self.title).strip()
        out = [_join(line1), _join(line2), "!! " + title]
        for c in self.compounds:
            for opts, mark in c.lines():
                _check(registry, "compound", opts)
                out.append(_join(opts) + (f" {mark}" if mark else ""))
        for m in self.mixtures:
            _check(registry, "mixture", list(m.options))
            line = _join(list(m.options))
            if m.comment:
                line += "  # " + re.sub(r"[\r\n]", " ", m.comment)
            out.append(line)
        return "\n".join(out) + "\n"


def _join(opts: list[Option]) -> str:
    return " ".join(o.render() for o in opts)


def _check(registry: CosmothermRegistry, area: str, opts: list[Option]) -> None:
    allowed = registry.allowed(area)  # type: ignore[arg-type]
    unknown = sorted({o.key for o in opts if o.key.lower() not in allowed})
    if unknown:
        raise ConfigError(
            f"COSMOtherm {area} keyword(s) {unknown} are not in the protocol registry; "
            "COSMOtherm would ignore them silently"
        )


# --- mixture line helpers --------------------------------------------------------------------


def fractions_vector(deck: InputDeck, fractions: dict[str, float]) -> str:
    """Sequential mole-fraction vector over all compounds; absent compounds are written as 0."""
    unknown = set(fractions) - {c.name for c in deck.compounds}
    if unknown:
        raise ConfigError(f"mixture refers to compounds not in the input: {sorted(unknown)}")
    if any(x < 0 for x in fractions.values()):
        raise ConfigError("negative mole fraction")
    return braces([fmt_float(fractions.get(c.name, 0.0)) for c in deck.compounds])


def simple_mixture(deck: InputDeck, temperature_k: float, fractions: dict[str, float], comment=""):
    return MixtureLine(
        (
            Option("tk", fmt_float(temperature_k)),
            Option("x", fractions_vector(deck, fractions)),
            Option("ctab"),
        ),
        comment,
    )


def salt_solubility(
    deck: InputDeck,
    temperature_k: float,
    solvent: dict[str, float],
    salt: dict[str, int],
    comment: str = "",
) -> MixtureLine:
    names = list(salt)
    for n in names:
        deck.index(n)
    return MixtureLine(
        (
            Option("tk", fmt_float(temperature_k)),
            Option("solub"),
            Option("xs", fractions_vector(deck, solvent)),
            Option("nsalt", braces(names)),
            Option("salt_n", braces([str(int(salt[n])) for n in names])),
        ),
        comment,
    )


def gamma_line(deck: InputDeck, temperature_k: float, solvent: dict[str, float], comment=""):
    return MixtureLine(
        (
            Option("tk", fmt_float(temperature_k)),
            Option("gamma"),
            Option("xg", fractions_vector(deck, solvent)),
        ),
        comment,
    )
