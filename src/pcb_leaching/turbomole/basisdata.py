"""Basis, auxiliary-basis, ECP and COSMO-radius data taken from harvested native evidence.

Inputs are built only from blocks that TURBOMOLE itself wrote for the named basis set on the
reference installation (``pcb-leaching turbomole harvest``). An element without evidence for
the required basis, auxiliary basis, ECP or COSMO radius is blocked, never approximated.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

from pcb_leaching.turbomole.evidence import block_digest, sha256_text
from pcb_leaching.turbomole.native import BasisBlock

# Elements whose def/def2 basis sets come with an ECP in the reference installation is an
# empirical fact read from the evidence (an ECP block exists), not a hard-coded list.


@dataclass(frozen=True)
class BlockRef:
    block: BasisBlock
    sha256: str
    sources: tuple[str, ...]  # evidence names that contain it


@dataclass
class EvidenceStore:
    root: Path
    names: list[str] = field(default_factory=list)
    blocks: dict[tuple[str, str, str], list[BlockRef]] = field(default_factory=dict)
    radii: dict[str, dict[float, list[str]]] = field(default_factory=dict)  # el -> r -> jobs
    evidence_sha256: dict[str, str] = field(default_factory=dict)

    @property
    def empty(self) -> bool:
        return not self.names

    def block(self, kind: str, element: str, name: str) -> BlockRef | None:
        refs = self.blocks.get((kind, element, name), [])
        return refs[0] if len(refs) == 1 else None

    def block_problem(self, kind: str, element: str, name: str) -> str | None:
        refs = self.blocks.get((kind, element, name), [])
        if not refs:
            return f"no native {kind} evidence for {element} {name}"
        if len(refs) > 1:
            return f"conflicting native {kind} blocks for {element} {name}"
        return None

    def radius(self, element: str) -> float | None:
        values = self.radii.get(element, {})
        return next(iter(values)) if len(values) == 1 else None

    def radius_problem(self, element: str) -> str | None:
        values = self.radii.get(element, {})
        if not values:
            return f"no native COSMO radius evidence for {element}"
        if len(values) > 1:
            return f"conflicting native COSMO radii for {element}: {sorted(values)}"
        return None

    def ecp_exists(self, element: str, name: str) -> bool:
        return ("ecp", element, name) in self.blocks

    def fingerprint(self) -> str:
        return sha256_text(json.dumps(self.evidence_sha256, sort_keys=True))


def load_store(root: Path) -> EvidenceStore:
    """Load every ``<root>/<name>/evidence.json`` with the shared ``<root>/blocks`` store."""
    store = EvidenceStore(root)
    if not root.is_dir():
        return store
    per_digest_sources: dict[str, set[str]] = {}
    per_digest_meta: dict[str, dict] = {}
    for ev_path in sorted(root.glob("*/evidence.json")):
        name = ev_path.parent.name
        raw = ev_path.read_bytes()
        store.evidence_sha256[name] = sha256_text(raw.decode("utf-8"))
        data = json.loads(raw)
        store.names.append(name)
        for digest, meta in data.get("blocks", {}).items():
            per_digest_sources.setdefault(digest, set()).add(name)
            per_digest_meta[digest] = meta
        for job in data.get("jobs", []):
            if job.get("role") == "tmolex_input":
                continue
            for el, r in job.get("cosmo_radii", {}).items():
                store.radii.setdefault(el, {}).setdefault(float(r), []).append(
                    f"{name}:{job['path']}"
                )
    for digest, meta in per_digest_meta.items():
        path = root / "blocks" / f"{digest}.txt"
        if not path.is_file():
            continue  # reported as missing evidence when requested
        body = path.read_text(encoding="utf-8")
        block = BasisBlock(meta["kind"], meta["element"], meta["name"], body)
        if block_digest(block.kind, block.element, block.name, body) != digest:
            continue  # corrupted or edited block: never used
        key = (block.kind, block.element, block.name)
        store.blocks.setdefault(key, []).append(
            BlockRef(block, digest, tuple(sorted(per_digest_sources[digest])))
        )
    return store


# --- evidence plus verified installed library -----------------------------------------------

RADIUS_QUALITY = {0: "some guess", 1: "reasonable guess", 2: "optimized"}


@dataclass
class CombinedStore:
    """Native evidence first; the installed library for what the evidence lacks.

    Library blocks are used only for (kind, name) families whose verification passed, and
    library radii only if every harvested radius matched. A stale verification (changed
    library or radii file) disables the library entirely.
    """

    evidence: EvidenceStore
    library: object | None = None  # pcb_leaching.turbomole.library.TurbomoleLibrary
    verification: dict | None = None
    library_problem: str | None = None
    _cache: dict = field(default_factory=dict)

    @property
    def root(self) -> Path:
        return self.evidence.root

    @property
    def names(self) -> list[str]:
        return self.evidence.names

    @property
    def empty(self) -> bool:
        return self.evidence.empty and self.library is None

    def _family_ok(self, kind: str, name: str) -> bool:
        return bool(
            self.library is not None
            and self.verification
            and f"{kind} {name}" in self.verification.get("passed_families", [])
        )

    def _library_ref(self, kind: str, element: str, name: str) -> BlockRef | None:
        key = (kind, element, name)
        if key not in self._cache:
            ref = None
            if self._family_ok(kind, name):
                b = self.library.block(kind, element, name)  # type: ignore[union-attr]
                if b is not None:
                    fh = self.library.file_hash(kind, element)  # type: ignore[union-attr]
                    ref = BlockRef(
                        b,
                        block_digest(b.kind, b.element, b.name, b.body),
                        (f"library:{kind}/{element.lower()}@{(fh or '')[:12]}",),
                    )
            self._cache[key] = ref
        return self._cache[key]

    def block(self, kind: str, element: str, name: str) -> BlockRef | None:
        if (kind, element, name) in self.evidence.blocks:
            return self.evidence.block(kind, element, name)
        return self._library_ref(kind, element, name)

    def block_problem(self, kind: str, element: str, name: str) -> str | None:
        if (kind, element, name) in self.evidence.blocks:
            return self.evidence.block_problem(kind, element, name)
        if self._library_ref(kind, element, name) is not None:
            return None
        if self.library is None:
            extra = f" ({self.library_problem})" if self.library_problem else ""
            return f"no native {kind} evidence for {element} {name}{extra}"
        if not self._family_ok(kind, name):
            return f"{kind} {name} family not verified against native evidence"
        return f"{kind} {element} {name} not in the installed TURBOMOLE library"

    def ecp_exists(self, element: str, name: str) -> bool:
        if self.evidence.ecp_exists(element, name):
            return True
        if any(k[1] == element and k[0] == "ecp" for k in self.evidence.blocks):
            return False  # evidence knows this element's ECPs; it has none of this name
        return self._library_ref("ecp", element, name) is not None

    def _library_radius(self, element: str) -> tuple[float, int] | None:
        if self.library is None or not (self.verification or {}).get("radii_passed"):
            return None
        return self.library.radii().get(element)  # type: ignore[union-attr]

    def radius(self, element: str) -> float | None:
        r = self.evidence.radius(element)
        if r is not None or self.evidence.radii.get(element):
            return r
        lib = self._library_radius(element)
        return lib[0] if lib else None

    def radius_problem(self, element: str) -> str | None:
        if self.evidence.radii.get(element):
            return self.evidence.radius_problem(element)
        if self._library_radius(element) is not None:
            return None
        return self.evidence.radius_problem(element)

    def radius_quality(self, element: str) -> str | None:
        lib = self.library.radii().get(element) if self.library is not None else None  # type: ignore[union-attr]
        return RADIUS_QUALITY.get(lib[1]) if lib else None

    def fingerprint(self) -> str:
        v = self.verification or {}
        parts = {
            "evidence": self.evidence.fingerprint(),
            "library": {
                "turbodir": v.get("turbodir"),
                "files": v.get("files"),
                "radii_sha256": v.get("radii_sha256"),
                "families": v.get("passed_families"),
            }
            if self.library is not None
            else None,
        }
        return sha256_text(json.dumps(parts, sort_keys=True))


def load_combined(evidence_root: Path, turbodir: Path | None, verification_path: Path):
    """Evidence store plus the installed library if a current verification exists."""
    from pcb_leaching.turbomole.library import (  # local import: optional component
        VERIFICATION_SCHEMA,
        TurbomoleLibrary,
        _sha,
    )

    ev = load_store(evidence_root)
    if not verification_path.is_file():
        return CombinedStore(
            ev,
            library_problem="installed library not verified "
            "(run 'pcb-leaching turbomole verify-library')",
        )
    v = json.loads(verification_path.read_text(encoding="utf-8"))
    if v.get("schema") != VERIFICATION_SCHEMA:
        return CombinedStore(ev, library_problem="library verification has an old schema")
    tdir = Path(v["turbodir"])
    if turbodir is not None and Path(turbodir).resolve() != tdir.resolve():
        return CombinedStore(ev, library_problem=f"library verified for {tdir}, not {turbodir}")
    radii_file = Path(v["radii_file"]) if v.get("radii_file") else None
    stale = []
    if radii_file is not None and (
        not radii_file.is_file() or _sha(radii_file) != v["radii_sha256"]
    ):
        stale.append(str(radii_file))
    from pcb_leaching.turbomole.library import KIND_DIRS

    for key, digest in v.get("files", {}).items():
        kind, element = key.split()
        path = tdir / KIND_DIRS[kind] / element.lower()
        if not path.is_file() or _sha(path) != digest:
            stale.append(str(path))
    if stale:
        return CombinedStore(
            ev,
            library_problem=(
                f"library changed since verification: {stale[:3]}; rerun verify-library"
            ),
        )
    return CombinedStore(ev, TurbomoleLibrary(tdir, radii_file), v)
