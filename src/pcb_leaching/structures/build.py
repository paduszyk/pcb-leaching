"""Candidate starting structures for library species (``pcb-leaching library build``).

A candidate is one seed geometry with one target multiplicity. Different geometries and spin
states of the same species are candidates, never separate species (spec 4.1). Generated
files are deterministic and carry their seed provenance.
"""

from __future__ import annotations

import json
import os
from dataclasses import asdict, dataclass, field
from pathlib import Path

from pcb_leaching.errors import DefinitionError, PcbLeachingError
from pcb_leaching.library.loader import Library
from pcb_leaching.library.models import Species
from pcb_leaching.provenance import sha256_bytes
from pcb_leaching.structures.complexes import build_complex_seeds, distance_table
from pcb_leaching.structures.geometry import centered, covalent_bonds, from_xyz, to_xyz
from pcb_leaching.structures.molecules import SEEDS
from pcb_leaching.turbomole.native import Atom

STRUCTURES_SCHEMA = 1
GENERATOR_VERSION = "1"
MANIFEST = "manifest.json"


@dataclass
class Candidate:
    species_id: str
    candidate_id: str  # "<geometry_id>_m<multiplicity>"
    geometry_id: str
    multiplicity: int
    kind: str  # "monatomic", "molecule", "complex"
    description: str
    xyz_file: str  # relative to the structures directory
    xyz_sha256: str
    elements: list[str]
    bonds: list[tuple[int, int]] = field(default_factory=list)  # organic bonds (0-based)
    metal_index: int | None = None
    donors: list[dict] = field(default_factory=list)  # {atom, ligand, seed_distance}
    ligand_atoms: dict[str, list[int]] = field(default_factory=dict)  # donor atom -> members
    seed: dict = field(default_factory=dict)


@dataclass
class StructureSet:
    candidates: dict[str, list[Candidate]]
    blocked: dict[str, str]  # species_id -> reason
    files: dict[str, str]  # relative path -> xyz text

    def manifest(self, definitions_fingerprint: str) -> dict:
        return {
            "schema": STRUCTURES_SCHEMA,
            "generator_version": GENERATOR_VERSION,
            "definitions_fingerprint": definitions_fingerprint,
            "note": "Starting seeds only; not optimized structures (spec 4.2).",
            "species": {
                sid: [asdict(c) for c in cands] for sid, cands in sorted(self.candidates.items())
            },
            "blocked": dict(sorted(self.blocked.items())),
        }


def _element_list(atoms: list[Atom]) -> list[str]:
    return [a.element for a in atoms]


def _check_composition(sp: Species, atoms: list[Atom]) -> None:
    counts: dict[str, int] = {}
    for a in atoms:
        counts[a.element] = counts.get(a.element, 0) + 1
    if counts != sp.elements:
        raise DefinitionError(f"{sp.id}: seed composition {counts} != definition {sp.elements}")


def _candidates_for(sp: Species) -> tuple[list[Candidate], dict[str, str]]:
    files: dict[str, str] = {}
    out: list[Candidate] = []

    def emit(geometry_id: str, atoms: list[Atom], kind: str, desc: str, **extra) -> None:
        rel = f"{sp.id}/{geometry_id}.xyz"
        text = to_xyz(atoms, f"{sp.id} {geometry_id} seed (charge {sp.charge:+d}); {desc}")
        files[rel] = text
        for m in sp.multiplicities:
            out.append(
                Candidate(
                    species_id=sp.id,
                    candidate_id=f"{geometry_id}_m{m}",
                    geometry_id=geometry_id,
                    multiplicity=m,
                    kind=kind,
                    description=desc,
                    xyz_file=rel,
                    xyz_sha256=sha256_bytes(text.encode()),
                    elements=_element_list(atoms),
                    **extra,
                )
            )

    if sp.kind == "monatomic_ion" or sum(sp.elements.values()) == 1:
        (el,) = sp.elements
        emit("atom", [Atom(el, 0.0, 0.0, 0.0)], "monatomic", "single atom; no optimization")
    elif sp.kind == "molecule":
        if sp.id not in SEEDS:
            raise DefinitionError(f"{sp.id}: no molecular seed defined")
        seed = SEEDS[sp.id]()
        atoms = centered(seed.atoms)
        _check_composition(sp, atoms)
        found = covalent_bonds(atoms)
        expected = {tuple(sorted(b)) for b in seed.bonds}
        if found != expected:
            raise DefinitionError(f"{sp.id}: seed connectivity differs from its definition")
        emit(
            "seed1",
            atoms,
            "molecule",
            seed.note,
            bonds=sorted(expected),
            seed={"method": "internal coordinates (pcb_leaching.structures.molecules)"},
        )
    elif sp.kind == "metal_complex":
        assert sp.metal is not None and sp.oxidation_state is not None
        state = f"{sp.metal.lower()}{sp.oxidation_state}"
        table = distance_table()
        for cs in build_complex_seeds(sp.metal, state, sp.ligands, sp.starting_geometry):
            _check_composition(sp, cs.atoms)
            emit(
                cs.geometry_id,
                cs.atoms,
                "complex",
                cs.description,
                metal_index=0,
                donors=[
                    {"atom": i, "ligand": lig, "seed_distance": round(d, 4)}
                    for i, lig, d in cs.donor_sites
                ],
                ligand_atoms={str(k): v for k, v in cs.ligand_atoms.items()},
                bonds=sorted((a, b) for a, b in covalent_bonds(cs.atoms, skip={0})),
                seed={
                    "method": "idealized polyhedron (pcb_leaching.structures.complexes)",
                    "shape": cs.shape,
                    "label": sp.starting_geometry,
                    "min_nonbonded_contact_a": round(cs.min_contact, 3),
                    "distances": {
                        lig: {
                            "distance_a": table[(state, lig)].distance,
                            "source": table[(state, lig)].source,
                        }
                        for lig in sp.ligands
                    },
                },
            )
    else:  # pragma: no cover - guarded by the Species model
        raise DefinitionError(f"{sp.id}: unknown species kind {sp.kind}")
    return out, files


def build_structures(lib: Library, species_ids: list[str]) -> StructureSet:
    candidates: dict[str, list[Candidate]] = {}
    blocked: dict[str, str] = {}
    files: dict[str, str] = {}
    for sid in species_ids:
        sp = lib.species[sid]
        try:
            cands, f = _candidates_for(sp)
        except PcbLeachingError as exc:
            blocked[sid] = str(exc)
            continue
        candidates[sid] = cands
        files.update(f)
    return StructureSet(candidates, blocked, files)


def write_structures(sset: StructureSet, directory: Path, definitions_fingerprint: str) -> Path:
    """Write seed XYZ files and the manifest. Existing seeds for other species are kept."""
    directory.mkdir(parents=True, exist_ok=True)
    for rel, text in sset.files.items():
        path = directory / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8", newline="\n")
    manifest_path = directory / MANIFEST
    merged = sset.manifest(definitions_fingerprint)
    if manifest_path.is_file():
        old = json.loads(manifest_path.read_text(encoding="utf-8"))
        if old.get("generator_version") == GENERATOR_VERSION:
            species = {**old.get("species", {}), **merged["species"]}
            blocked = {k: v for k, v in old.get("blocked", {}).items() if k not in species}
            blocked.update(merged["blocked"])
            merged["species"] = dict(sorted(species.items()))
            merged["blocked"] = dict(sorted(blocked.items()))
    tmp = manifest_path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(merged, indent=1) + "\n", encoding="utf-8")
    os.replace(tmp, manifest_path)
    return manifest_path


@dataclass(frozen=True)
class LoadedCandidate:
    candidate: Candidate
    atoms: list[Atom]


def load_candidates(directory: Path) -> tuple[dict[str, list[LoadedCandidate]], dict[str, str]]:
    """Read the manifest and seed files, verifying each file's hash."""
    path = directory / MANIFEST
    if not path.is_file():
        raise PcbLeachingError(
            f"No starting structures in {directory}; run 'pcb-leaching library build' first."
        )
    data = json.loads(path.read_text(encoding="utf-8"))
    out: dict[str, list[LoadedCandidate]] = {}
    for sid, cands in data.get("species", {}).items():
        for raw in cands:
            raw["bonds"] = [tuple(b) for b in raw.get("bonds", [])]
            c = Candidate(**raw)
            text = (directory / c.xyz_file).read_text(encoding="utf-8")
            if sha256_bytes(text.encode()) != c.xyz_sha256:
                raise PcbLeachingError(
                    f"Seed file {c.xyz_file} changed since it was generated; rerun library build."
                )
            out.setdefault(sid, []).append(LoadedCandidate(c, from_xyz(text)))
    return out, data.get("blocked", {})
