"""Read basis, auxiliary-basis and ECP blocks and COSMO radii from the installed TURBOMOLE.

Library files (``$TURBODIR/basen/<el>``, ``jbasen/<el>``) consist of ``*``-delimited
sections: a header section lists one or more names of a block (``cu def-TZVP``,
``cu def-TZVPP``) with ``#`` comments, and the following section is the body. A body line
``-> cu TZV`` includes the body of block ``cu TZV`` from the same file. ECPs are in the
``$ecp`` group of the ``basen`` file.

COSMO radii come from ``radii.cosmo`` of the vendor ``calculate`` driver, the file named by
its protocol definitions (``%radii_file = radii.cosmo`` in BP-TZVP-COSMO.def and
BP-TZVPD-FINE-COSMO-SP.def), with the quality flag of every entry (0 = some guess,
1 = reasonable guess, 2 = optimized).

Nothing read here is used until :func:`verify_library` has shown that the reader reproduces
every block and radius harvested from native TmoleX jobs (spec 5.5.2). Standard library only.
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

from pcb_leaching.turbomole.native import BasisBlock, NativeFormatError

KIND_DIRS = {"basis": "basen", "jbas": "jbasen", "ecp": "basen"}
KIND_GROUPS = {"basis": "basis", "jbas": "jbas", "ecp": "ecp"}
MAX_INCLUDE_DEPTH = 10
VERIFICATION_FILE = "library-verification.json"
VERIFICATION_SCHEMA = 1


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _group_lines(text: str, group: str) -> list[str]:
    lines: list[str] = []
    inside = False
    for line in text.splitlines():
        if line.startswith("$"):
            if inside:
                break
            inside = line.split()[0] == f"${group}"
            continue
        if inside:
            lines.append(line.rstrip())
    return lines


def _sections(lines: list[str]) -> list[list[str]]:
    out: list[list[str]] = []
    cur: list[str] | None = None
    for line in lines:
        if line.strip() == "*":
            if cur is not None:
                out.append(cur)
            cur = []
        elif cur is not None:
            cur.append(line)
    if cur:
        out.append(cur)
    return out


def _header_names(section: list[str], symbol: str) -> list[str] | None:
    """Names if ``section`` is a header for ``symbol`` (every data line '<sym> <name>')."""
    data = [ln.strip() for ln in section if ln.strip() and not ln.lstrip().startswith("#")]
    if not data:
        return None
    names = []
    for ln in data:
        parts = ln.split(None, 1)
        if len(parts) != 2 or parts[0].lower() != symbol:
            return None
        names.append(parts[1].strip())
    return names


@dataclass
class LibraryFile:
    path: Path
    sha256: str
    blocks: dict[str, list[str]]  # name -> raw body lines (comments removed)


def parse_library_file(path: Path, element: str, group: str) -> LibraryFile:
    symbol = element.lower()
    sections = _sections(_group_lines(path.read_text(encoding="utf-8", errors="replace"), group))
    blocks: dict[str, list[str]] = {}
    i = 0
    while i < len(sections):
        names = _header_names(sections[i], symbol)
        if names is None or i + 1 >= len(sections):
            i += 1
            continue
        body = [ln for ln in sections[i + 1] if ln.strip() and not ln.lstrip().startswith("#")]
        for n in names:
            blocks.setdefault(n, body)
        i += 2
    return LibraryFile(path, _sha(path), blocks)


def _expand(lib: LibraryFile, name: str, symbol: str, depth: int = 0) -> list[str]:
    if depth > MAX_INCLUDE_DEPTH:
        raise NativeFormatError(f"include depth exceeded at {symbol} {name}")
    if name not in lib.blocks:
        raise NativeFormatError(f"{lib.path}: no block {symbol} {name}")
    out: list[str] = []
    for ln in lib.blocks[name]:
        m = re.match(r"^\s*->\s*(\S+)\s+(.+?)\s*$", ln)
        if m:
            if m.group(1).lower() != symbol:
                raise NativeFormatError(f"cross-element include {ln.strip()!r} in {lib.path}")
            out += _expand(lib, m.group(2), symbol, depth + 1)
        else:
            out.append(ln)
    return out


@dataclass
class TurbomoleLibrary:
    turbodir: Path
    radii_file: Path | None
    _files: dict[tuple[str, str], LibraryFile | None] = field(default_factory=dict)
    _radii: dict[str, tuple[float, int]] | None = None

    def _file(self, kind: str, element: str) -> LibraryFile | None:
        key = (kind, element)
        if key not in self._files:
            path = self.turbodir / KIND_DIRS[kind] / element.lower()
            self._files[key] = (
                parse_library_file(path, element, KIND_GROUPS[kind]) if path.is_file() else None
            )
        return self._files[key]

    def block(self, kind: str, element: str, name: str) -> BasisBlock | None:
        lib = self._file(kind, element)
        if lib is None or name not in lib.blocks:
            return None
        body = "\n".join(_expand(lib, name, element.lower())) + "\n"
        return BasisBlock(kind, element, name, body)

    def file_hash(self, kind: str, element: str) -> str | None:
        lib = self._file(kind, element)
        return lib.sha256 if lib else None

    def radii(self) -> dict[str, tuple[float, int]]:
        if self._radii is None:
            self._radii = {}
            if self.radii_file and self.radii_file.is_file():
                for line in self.radii_file.read_text(encoding="utf-8").splitlines():
                    p = line.split("#", 1)[0].split()
                    if len(p) >= 3:
                        sym = p[0][:1].upper() + p[0][1:].lower()
                        r = float(p[1])
                        if r > 0:
                            self._radii[sym] = (r, int(p[2]))
        return self._radii


# --- numerical comparison of blocks ----------------------------------------------------------

_NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")


def block_numbers(body: str) -> tuple[list[str], list[float]]:
    """Shell/label tokens and all numbers of a block, in order, for semantic comparison."""
    labels: list[str] = []
    numbers: list[float] = []
    for ln in body.splitlines():
        if not ln.strip() or ln.lstrip().startswith("#"):
            continue
        for tok in ln.replace("=", " ").split():
            if _NUM.fullmatch(tok):
                numbers.append(float(tok.replace("D", "E").replace("d", "e")))
            else:
                labels.append(tok.lower())
    return labels, numbers


def blocks_equal(a: str, b: str, rel: float = 1e-9) -> bool:
    la, na = block_numbers(a)
    lb, nb = block_numbers(b)
    if la != lb or len(na) != len(nb):
        return False
    return all(abs(x - y) <= rel * max(1.0, abs(x), abs(y)) for x, y in zip(na, nb, strict=True))


# --- verification against harvested native evidence -----------------------------------------


@dataclass
class LibraryVerification:
    turbodir: str
    radii_file: str | None
    radii_sha256: str | None
    families: dict[str, dict]  # "kind name" -> {verified, matched, mismatched, missing}
    radii: dict[str, dict]  # element -> {library, quality, evidence, match}
    files: dict[str, str]  # "kind element" -> sha256
    passed_families: list[str]
    radii_passed: bool

    def to_dict(self) -> dict:
        return {"schema": VERIFICATION_SCHEMA, **self.__dict__}


def verify_library(library: TurbomoleLibrary, store) -> LibraryVerification:
    """Compare every harvested block and radius with what the library reader produces.

    A (kind, name) family is verified only if every harvested element of it is reproduced
    numerically and none is missing from the library.
    """
    families: dict[str, dict] = {}
    files: dict[str, str] = {}
    for (kind, element, name), refs in sorted(store.blocks.items()):
        fam = families.setdefault(
            f"{kind} {name}", {"matched": [], "mismatched": [], "missing": [], "conflict": []}
        )
        if len(refs) != 1:
            fam["conflict"].append(element)
            continue
        lib_block = library.block(kind, element, name)
        h = library.file_hash(kind, element)
        if h:
            files[f"{kind} {element}"] = h
        if lib_block is None:
            fam["missing"].append(element)
        elif blocks_equal(lib_block.body, refs[0].block.body):
            fam["matched"].append(element)
        else:
            fam["mismatched"].append(element)
    passed = []
    for key, fam in families.items():
        fam["verified"] = bool(fam["matched"]) and not (
            fam["mismatched"] or fam["missing"] or fam["conflict"]
        )
        if fam["verified"]:
            passed.append(key)
    radii: dict[str, dict] = {}
    lib_radii = library.radii()
    for el, values in sorted(store.radii.items()):
        lib = lib_radii.get(el)
        radii[el] = {
            "evidence": sorted(values),
            "library": lib[0] if lib else None,
            "quality": lib[1] if lib else None,
            "match": bool(lib) and len(values) == 1 and abs(next(iter(values)) - lib[0]) < 1e-9,
        }
    rf = library.radii_file
    return LibraryVerification(
        turbodir=str(library.turbodir),
        radii_file=str(rf) if rf else None,
        radii_sha256=_sha(rf) if rf and rf.is_file() else None,
        families=families,
        radii=radii,
        files=files,
        passed_families=sorted(passed),
        radii_passed=bool(radii) and all(r["match"] for r in radii.values()),
    )


def write_verification(v: LibraryVerification, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(v.to_dict(), indent=1, sort_keys=True) + "\n", encoding="utf-8")
