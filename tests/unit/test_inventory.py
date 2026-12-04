"""Exact inventory, composition, charge and balance checks for the curated definitions."""

import shutil
from collections import Counter
from importlib import resources
from pathlib import Path

import pytest

from pcb_leaching.library.loader import load_library
from pcb_leaching.library.validation import parse_complex_id, smiles_formal_charge, validate_species
from pcb_leaching.thermodynamics.definitions import validate_reactions, validate_salts

SOLVENT = {"ch", "cl", "oxa", "mal", "for", "wat", "h2o2", "gly", "glyzw", "na", "oh"}
ACID_BASE = {"h3o", "hoxa", "ox", "hmal", "mal2", "form", "glym", "glyp"}
BARE = {"ag1", "cu2", "au1", "au3", "ni2", "fe2", "fe3", "sn2", "sn4", "al3", "pb2"}


def test_exact_counts(lib):
    assert len(lib.species) == 126
    assert {s.id for s in lib.in_collection("solvent_components")} == SOLVENT
    assert {s.id for s in lib.in_collection("acid_base_components")} == ACID_BASE
    assert {s.id for s in lib.in_collection("bare_metal_ions")} == BARE
    default_metal = lib.metal_species()
    assert len(default_metal) == 86  # 11 bare + 75 coordinated
    assert sum(1 for s in default_metal if s.kind == "metal_complex") == 75
    optional = [s for s in lib.species.values() if s.metal and s.selection == "optional"]
    assert len(optional) == 21
    assert lib.in_collection("metal_peroxide_complexes") == []
    assert len(lib.salts) == 107
    assert len(lib.reactions) == 138 + 35  # spec 9.8.1 + user-defined exchanges (Milestone 5)
    assert sum(r.source == "spec" for r in lib.reactions.values()) == 138


def test_per_metal_core_counts(lib):
    counts = Counter(s.id.split("_")[0] for s in lib.metal_species() if s.kind == "metal_complex")
    assert counts == {
        "ag1": 7,
        "cu2": 10,
        "au1": 4,
        "au3": 6,
        "ni2": 7,
        "fe2": 7,
        "fe3": 7,
        "sn2": 7,
        "sn4": 7,
        "al3": 6,
        "pb2": 7,
    }


def test_no_validation_errors(lib):
    issues = validate_species(lib) + validate_salts(lib) + validate_reactions(lib)
    assert [str(i) for i in issues if i.severity == "error"] == []
    warned = {i.subject for i in issues if i.severity == "warning"}
    assert warned == {"ag1_1_cl", "cu2_1_cl", "au1_1_cl"}


@pytest.mark.parametrize(
    ("sid", "charge", "formula", "cn", "mults", "collection"),
    [
        ("cu2_1_cl_3_wat", 1, "ClCuH6O3", 4, (2,), "metal_chloride_water_complexes"),
        ("au3_4_cl", -1, "AuCl4", 4, (1, 3), "metal_chloride_complexes"),
        ("ni2_4_cl", -2, "Cl4Ni", 4, (3, 1), "metal_chloride_complexes"),
        ("sn4_6_wat", 4, "H12O6Sn", 6, (1,), "hydrated_metal_ions"),
        ("fe3_2_cl_1_ox_2_wat", -1, "C2H4Cl2FeO6", 6, (6, 4, 2), "metal_chloride_hbd_complexes"),
        ("ni2_2_cl_1_mal2_2_wat", -2, "C3H6Cl2NiO6", 6, (3,), "metal_chloride_hbd_complexes"),
        ("ag1_1_form_1_wat", 0, "CH3AgO3", 2, (1,), "metal_hbd_complexes"),
        ("au3", 3, "Au", 0, (3, 1), "bare_metal_ions"),
    ],
)
def test_spec_rows(lib, sid, charge, formula, cn, mults, collection):
    sp = lib.species[sid]
    assert (sp.charge, sp.formula, sp.coordination_number, sp.multiplicities, sp.collection) == (
        charge,
        formula,
        cn,
        mults,
        collection,
    )


def test_optional_species_excluded_from_default(lib):
    for s in lib.species.values():
        if s.collection in (
            "acid_base_components",
            "metal_hbd_complexes",
            "metal_chloride_hbd_complexes",
        ):
            assert s.selection == "optional"


def test_salts_electroneutral_one_metal(lib):
    for salt in lib.salts.values():
        assert sum(lib.species[c].charge * nu for c, nu in salt.components.items()) == 0, (
            salt.salt_id
        )
        metal = lib.species[salt.metal_species].metal
        assert (
            sum(lib.species[c].elements.get(metal, 0) * nu for c, nu in salt.components.items())
            == 1
        )
    assert lib.salts["salt_cu2_4_cl"].components == {"cu2_4_cl": 1, "ch": 2}
    assert lib.salts["salt_au3_1_cl_3_wat"].components == {"au3_1_cl_3_wat": 1, "cl": 2}
    assert lib.salts["salt_fe3_1_mal2_4_wat"].components == {"fe3_1_mal2_4_wat": 1, "cl": 1}


def test_reaction_roles_and_spot_checks(lib):
    roles = Counter(r.role for r in lib.reactions.values())
    assert roles == {
        "core candidate": 104,
        "optional organic": 18,
        "optional mixed organic": 3,
        "optional acid/base": 13,
        "core extension": 35,
    }
    ext = {r.reaction_id: r for r in lib.reactions.values() if r.source == "extension"}
    assert all(r.role == "core extension" for r in ext.values())
    assert ext["exchange_cu2_4_cl"].signed() == {
        "cu2_6_wat": -1,
        "cl": -4,
        "cu2_4_cl": 1,
        "wat": 6,
    }
    assert ext["exchange_cu2_4_wat"].signed() == {"cu2_6_wat": -1, "cu2_4_wat": 1, "wat": 2}
    # 29 spec exchanges (mixed products) + 35 extensions (pure chloro and other aqua forms).
    exchanges = [r for r in lib.reactions.values() if r.reaction_id.startswith("exchange_")]
    assert len(exchanges) == 29 + 35
    rx = lib.reactions["exchange_sn4_5_cl_1_wat"]
    assert rx.signed() == {"sn4_6_wat": -1, "cl": -5, "sn4_5_cl_1_wat": 1, "wat": 5}
    assert lib.reactions["water_neutralization"].signed() == {"h3o": -1, "oh": -1, "wat": 2}


def test_parse_complex_id():
    assert parse_complex_id("cu2_1_cl_3_wat") == ("cu", 2, [("cl", 1), ("wat", 3)])
    assert parse_complex_id("ni2_2_cl_1_mal2_2_wat")[2] == [("cl", 2), ("mal2", 1), ("wat", 2)]
    with pytest.raises(ValueError):
        parse_complex_id("cu2_cl_3")


def test_smiles_charge():
    assert smiles_formal_charge("[NH3+]CC(=O)[O-]") == 0
    assert smiles_formal_charge("[Sn+4]") == 4
    assert smiles_formal_charge("[O-]C(=O)CC(=O)[O-]") == -2


def _copy_defs(tmp_path: Path) -> Path:
    src = resources.files("pcb_leaching.definitions")
    for entry in src.iterdir():
        if entry.name.endswith((".csv", ".yaml")):
            (tmp_path / entry.name).write_bytes(entry.read_bytes())
    return tmp_path


def _mutate(path: Path, old: str, new: str) -> None:
    text = path.read_text()
    assert old in text
    path.write_text(text.replace(old, new, 1))


@pytest.mark.parametrize(
    ("file", "old", "new", "code"),
    [
        (
            "species.csv",
            "cu2_2_cl,[CuCl2],metal_chloride_complexes,default,metal_complex,Cu,2,0,",
            "cu2_2_cl,[CuCl2],metal_chloride_complexes,default,metal_complex,Cu,2,1,",
            "charge.mismatch",
        ),
        ("species.csv", "Cl:2;Cu:1,cl:2,2,2", "Cl:2;Cu:1,cl:2,2,1", "spin.parity"),
        ("species.csv", "Cl:2;Cu:1,cl:2,2,", "Cl:3;Cu:1,cl:2,2,", "formula.mismatch"),
        (
            "salts.csv",
            "salt_cu2_4_cl,cu2_4_cl,cu2_4_cl:1;ch:2",
            "salt_cu2_4_cl,cu2_4_cl,cu2_4_cl:1;ch:1",
            "salt.electroneutrality",
        ),
        (
            "reactions.csv",
            "formation_cu2_4_cl,cu2:1;cl:4",
            "formation_cu2_4_cl,cu2:1;cl:3",
            "reaction.element_balance",
        ),
    ],
)
def test_validation_detects_tampering(tmp_path, file, old, new, code):
    root = _copy_defs(tmp_path)
    _mutate(root / file, old, new)
    lib = load_library(root)
    codes = {i.code for i in validate_species(lib) + validate_salts(lib) + validate_reactions(lib)}
    assert code in codes


def test_extension_reaction_validated_and_duplicates_reported(tmp_path):
    root = _copy_defs(tmp_path)
    _mutate(
        root / "reactions_extensions.csv",
        "cu2_6_wat:1;cl:4,cu2_4_cl:1;wat:6",
        "cu2_6_wat:1;cl:3,cu2_4_cl:1;wat:6",
    )
    lib = load_library(root)
    assert "reaction.element_balance" in {i.code for i in validate_reactions(lib)}
    (tmp_path / "b").mkdir()
    root2 = _copy_defs(tmp_path / "b")
    spec_line = (root2 / "reactions.csv").read_text().splitlines()[1]
    with (root2 / "reactions_extensions.csv").open("a") as fh:
        fh.write(spec_line + "\n")
    assert any("duplicate" in i for i in load_library(root2).load_issues)


def test_extension_file_is_optional(tmp_path):
    root = _copy_defs(tmp_path)
    (root / "reactions_extensions.csv").unlink()
    assert len(load_library(root).reactions) == 138


def test_duplicate_species_reported(tmp_path):
    root = _copy_defs(tmp_path)
    lines = (root / "species.csv").read_text().splitlines()
    (root / "species.csv").write_text("\n".join([*lines, lines[1]]) + "\n")
    lib = load_library(root)
    assert any(i.code == "load.duplicate" for i in validate_species(lib))


def test_definitions_unchanged_by_loading(tmp_path):
    root = _copy_defs(tmp_path)
    before = {p.name: p.read_bytes() for p in root.iterdir()}
    load_library(root)
    assert before == {p.name: p.read_bytes() for p in root.iterdir()}
    shutil.rmtree(root)


def test_materializer_reproduces_committed_tables(tmp_path):
    """The transcription tool must regenerate the committed CSV files byte for byte."""
    import runpy
    import sys

    repo = Path(__file__).resolve().parents[2]
    tool = repo / "tools" / "materialize_spec_tables.py"
    if not tool.is_file():
        pytest.skip("source checkout only")
    argv = sys.argv
    try:
        sys.argv = [str(tool), str(tmp_path)]
        runpy.run_path(str(tool), run_name="__main__")
    finally:
        sys.argv = argv
    committed = resources.files("pcb_leaching.definitions")
    for name in ("species.csv", "ligands.csv", "salts.csv", "reactions.csv"):
        assert (tmp_path / name).read_bytes() == committed.joinpath(name).read_bytes(), name
