"""Starting structures: seeds, isomers, composition, connectivity and identity checks."""

from __future__ import annotations

import math

import pytest

from pcb_leaching.structures.build import build_structures, load_candidates, write_structures
from pcb_leaching.structures.complexes import LABEL_SHAPES, build_complex_seeds
from pcb_leaching.structures.geometry import angle_deg, covalent_bonds, from_xyz, sub
from pcb_leaching.structures.identity import check_identity
from pcb_leaching.structures.molecules import SEEDS
from pcb_leaching.turbomole.native import Atom


def test_every_core_label_has_shapes(lib):
    labels = {s.starting_geometry for s in lib.species.values() if s.kind == "metal_complex"}
    core = {
        s.starting_geometry
        for s in lib.species.values()
        if s.kind == "metal_complex" and s.selection == "default"
    }
    assert core <= set(LABEL_SHAPES)
    assert labels - set(LABEL_SHAPES) <= {
        "linear monodentate",
        "octahedral monodentate",
        "square planar monodentate",
    }


def test_build_all_species(lib, tmp_path):
    sset = build_structures(lib, list(lib.species))
    # 19 molecular/monatomic + 11 bare ions + 75 core complexes + 3 Cu/Ni oxalato complexes;
    # 18 optional chelates blocked (other ligands, or oxalate without a seed distance).
    assert len(sset.candidates) == 108
    assert len(sset.blocked) == 18
    assert all("organic chelates" in r or r.endswith("-ox") for r in sset.blocked.values()), (
        sset.blocked
    )
    # Every candidate multiplicity from the definitions is present.
    for sid, cands in sset.candidates.items():
        geoms = {c.geometry_id for c in cands}
        assert len(cands) == len(geoms) * len(lib.species[sid].multiplicities)
    write_structures(sset, tmp_path, "fp")
    loaded, blocked = load_candidates(tmp_path)
    assert len(loaded) == 108 and len(blocked) == 18
    again = build_structures(lib, list(lib.species))
    assert again.files == sset.files  # deterministic


def test_oxalate_chelate_seeds(lib):
    sset = build_structures(lib, ["cu2_1_ox_2_wat", "cu2_2_ox", "ni2_1_ox_4_wat"])
    assert not sset.blocked
    geoms = {sid: sorted({c.geometry_id for c in cs}) for sid, cs in sset.candidates.items()}
    assert geoms == {
        "cu2_1_ox_2_wat": ["dtd", "sqpl-cis"],
        "cu2_2_ox": ["sqpl"],
        "ni2_1_ox_4_wat": ["oct-cis"],
    }
    c = next(c for c in sset.candidates["cu2_2_ox"])
    atoms = from_xyz(sset.files[c.xyz_file])
    # Two planar five-membered rings: each C bonded to one donor O, one C and one outer O.
    assert len(c.bonds) == 10
    for i, j in c.bonds:
        d = math.dist(atoms[i].xyz, atoms[j].xyz)
        assert 1.2 < d < 1.6
    assert all(abs(a.z) < 1e-9 for a in atoms)
    assert c.seed["min_nonbonded_contact_a"] > 2.5


def test_seed_file_tamper_detected(lib, tmp_path):
    sset = build_structures(lib, ["wat"])
    write_structures(sset, tmp_path, "fp")
    p = tmp_path / "wat" / "seed1.xyz"
    p.write_text(p.read_text().replace("seed", "edited", 1))
    with pytest.raises(Exception, match="changed"):
        load_candidates(tmp_path)


@pytest.mark.parametrize("sid", sorted(SEEDS))
def test_molecule_seeds(lib, sid):
    seed = SEEDS[sid]()
    counts: dict[str, int] = {}
    for a in seed.atoms:
        counts[a.element] = counts.get(a.element, 0) + 1
    assert counts == lib.species[sid].elements
    assert covalent_bonds(seed.atoms) == {tuple(sorted(b)) for b in seed.bonds}


def test_h2o2_is_nonplanar():
    a = SEEDS["h2o2"]().atoms
    o1, o2, h1, h2 = (x.xyz for x in a)
    n1 = sub(h1, o1)
    n2 = sub(h2, o2)
    axis = sub(o2, o1)

    def proj(v):
        d = sum(x * y for x, y in zip(v, axis, strict=True)) / sum(x * x for x in axis)
        return tuple(x - d * y for x, y in zip(v, axis, strict=True))

    dih = angle_deg(proj(n1), proj(n2))
    assert 100 < dih < 125


def test_isomers_cis_trans_fac_mer():
    ids = lambda m, s, lig, lab: [x.geometry_id for x in build_complex_seeds(m, s, lig, lab)]  # noqa: E731
    assert ids("Ni", "ni2", {"cl": 2, "wat": 4}, "cis/trans octahedral") == ["oct-trans", "oct-cis"]
    assert sorted(ids("Ni", "ni2", {"cl": 3, "wat": 3}, "fac/mer octahedral")) == [
        "oct-fac",
        "oct-mer",
    ]
    assert sorted(ids("Au", "au3", {"cl": 2, "wat": 2}, "cis/trans square planar")) == [
        "sqpl-cis",
        "sqpl-trans",
    ]
    jt = ids("Cu", "cu2", {"cl": 2, "wat": 4}, "cis/trans elongated octahedral")
    assert sorted(jt) == ["eoct-cis-0ax", "eoct-cis-1ax", "eoct-trans-0ax", "eoct-trans-2ax"]
    assert ids("Cu", "cu2", {"cl": 4}, "distorted tetrahedral / square planar") == ["dtd", "sqpl"]


def test_complex_seed_geometry():
    (seed,) = [s for s in build_complex_seeds("Fe", "fe3", {"wat": 6}, "octahedral")]
    m = seed.atoms[0]
    assert m.element == "Fe"
    for idx, lig, _d in seed.donor_sites:
        assert lig == "wat"
        assert math.dist(m.xyz, seed.atoms[idx].xyz) == pytest.approx(2.00)
        o = seed.atoms[idx].xyz
        for h in seed.ligand_atoms[idx][1:]:
            hpos = seed.atoms[h].xyz
            assert math.dist(o, hpos) == pytest.approx(0.97)
            # hydrogens point away from the metal
            assert math.dist(m.xyz, hpos) > math.dist(m.xyz, o)
    assert seed.min_contact > 2.0


def _complex_job(lib, sid):
    sset = build_structures(lib, [sid])
    c = sset.candidates[sid][0]
    from pcb_leaching.structures.geometry import from_xyz

    atoms = from_xyz(sset.files[c.xyz_file])
    return c, atoms


def test_identity_detects_ligand_loss_and_proton_transfer(lib):
    c, atoms = _complex_job(lib, "cu2_1_cl_3_wat")
    ok = check_identity(
        kind=c.kind,
        seed_atoms=atoms,
        final_atoms=atoms,
        bonds=c.bonds,
        metal_index=0,
        donors=c.donors,
        seed_shape=c.geometry_id,
    )
    assert ok.ok and ok.info["closest_ideal_shape"] == "sqpl"
    # Move one water oxygen (with its H) far away: ligand loss.
    d = c.donors[-1]["atom"]
    moved = [
        Atom(a.element, a.x + (6.0 if i in c.ligand_atoms[str(d)] else 0), a.y, a.z)
        for i, a in enumerate(atoms)
    ]
    res = check_identity(
        kind=c.kind,
        seed_atoms=atoms,
        final_atoms=moved,
        bonds=c.bonds,
        metal_index=0,
        donors=c.donors,
        seed_shape=c.geometry_id,
    )
    assert not res.ok and any("dissociated" in p for p in res.problems)
    # Proton transfer from water to chloride: a broken O-H and a new H-Cl bond.
    cl = next(x["atom"] for x in c.donors if x["ligand"] == "cl")
    h = c.ligand_atoms[str(c.donors[-1]["atom"])][1]
    clp = atoms[cl].xyz
    transferred = [
        Atom(a.element, *(clp[0] + 1.27, clp[1], clp[2])) if i == h else a
        for i, a in enumerate(atoms)
    ]
    res = check_identity(
        kind=c.kind,
        seed_atoms=atoms,
        final_atoms=transferred,
        bonds=c.bonds,
        metal_index=0,
        donors=c.donors,
        seed_shape=c.geometry_id,
    )
    assert not res.ok and any("proton transfer" in p for p in res.problems)


def test_identity_reports_shape_change_without_failing(lib):
    sset = build_structures(lib, ["cu2_4_cl"])
    from pcb_leaching.structures.geometry import from_xyz

    td = next(c for c in sset.candidates["cu2_4_cl"] if c.geometry_id == "dtd")
    sq = next(c for c in sset.candidates["cu2_4_cl"] if c.geometry_id == "sqpl")
    res = check_identity(
        kind="complex",
        seed_atoms=from_xyz(sset.files[td.xyz_file]),
        final_atoms=from_xyz(sset.files[sq.xyz_file]),
        bonds=td.bonds,
        metal_index=0,
        donors=td.donors,
        seed_shape=td.geometry_id,
    )
    assert res.ok and res.info.get("shape_changed") is True
