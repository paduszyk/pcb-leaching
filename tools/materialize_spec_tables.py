"""Development tool: transcribe spec v1.0 Sections 4.3-4.7 and 9.8.1 into explicit CSV tables.

Usage: python tools/materialize_spec_tables.py src/pcb_leaching/definitions

Run once at repository initialization. Elemental counts are computed here from ligand formulas
and written explicitly; the package re-validates them independently and never infers
composition from IDs at runtime. Re-running must reproduce the committed files byte for byte;
any intentional definition change must be reviewed and recorded in Git.
"""

import csv
import re
import sys
from collections import Counter
from pathlib import Path

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)


def parse(formula: str) -> Counter:
    c = Counter()
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        c[el] += int(n) if n else 1
    return c


def hill(c: Counter) -> str:
    keys = list(c)
    order = (
        (["C", "H"] + sorted(k for k in keys if k not in ("C", "H"))) if "C" in c else sorted(keys)
    )
    return "".join(f"{k}{c[k] if c[k] != 1 else ''}" for k in order if c.get(k))


def elements_str(c: Counter) -> str:
    return ";".join(f"{k}:{c[k]}" for k in sorted(c) if c[k])


METAL_EL = {
    "ag": "Ag",
    "cu": "Cu",
    "au": "Au",
    "ni": "Ni",
    "fe": "Fe",
    "sn": "Sn",
    "al": "Al",
    "pb": "Pb",
}
LIGANDS = {  # id: (formula, charge, denticity, name)
    "cl": ("Cl", -1, 1, "chloride"),
    "ox": ("C2O4", -2, 2, "oxalate"),
    "mal2": ("C3H2O4", -2, 2, "malonate"),
    "glym": ("C2H4NO2", -1, 2, "glycinate"),
    "form": ("CHO2", -1, 1, "formate"),
    "wat": ("H2O", 0, 1, "water"),
}
LIGAND_ORDER = ["cl", "ox", "mal2", "glym", "form", "wat"]

rows = []

# ---- 4.3 solvent and acid-base species -------------------------------------------------
SOLV = [
    ("ch", "choline", "C5H14NO", 1, "C[N+](C)(C)CCO", "all DES"),
    ("cl", "chloride", "Cl", -1, "[Cl-]", "all DES"),
    ("oxa", "oxalic acid", "C2H2O4", 0, "O=C(O)C(=O)O", "S01"),
    ("mal", "malonic acid", "C3H4O4", 0, "O=C(O)CC(=O)O", "S02/S03"),
    ("for", "formic acid", "CH2O2", 0, "O=CO", "S04"),
    ("wat", "water", "H2O", 0, "O", "all hydrated formulations/reference"),
    ("h2o2", "hydrogen peroxide", "H2O2", 0, "OO", "all peroxide formulations"),
    ("gly", "glycine, neutral tautomer", "C2H5NO2", 0, "NCC(=O)O", "S03 candidate"),
    ("glyzw", "glycine, zwitterion", "C2H5NO2", 0, "[NH3+]CC(=O)[O-]", "S03 candidate"),
    ("na", "sodium", "Na", 1, "[Na+]", "S03"),
    ("oh", "hydroxide", "HO", -1, "[OH-]", "formal S03 bookkeeping only"),
    ("h3o", "hydronium", "H3O", 1, "[OH3+]", "optional proton balance"),
    ("hoxa", "hydrogen oxalate", "C2HO4", -1, "O=C(O)C(=O)[O-]", "optional acid/ligand"),
    ("ox", "oxalate", "C2O4", -2, "[O-]C(=O)C(=O)[O-]", "optional acid/ligand"),
    ("hmal", "hydrogen malonate", "C3H3O4", -1, "O=C(O)CC(=O)[O-]", "S03 acid/base candidate"),
    ("mal2", "malonate", "C3H2O4", -2, "[O-]C(=O)CC(=O)[O-]", "S03 acid/base candidate"),
    ("form", "formate", "CHO2", -1, "O=C[O-]", "optional acid/ligand"),
    ("glym", "glycinate", "C2H4NO2", -1, "NCC(=O)[O-]", "S03 acid/base candidate"),
    ("glyp", "glycinium", "C2H6NO2", 1, "[NH3+]CC(=O)O", "S03 acid/base candidate"),
]
SOLVENT_IDS = {"ch", "cl", "oxa", "mal", "for", "wat", "h2o2", "gly", "glyzw", "na", "oh"}
for sid, name, f, q, smi, role in SOLV:
    c = parse(f)
    solvent = sid in SOLVENT_IDS
    flags = []
    if sid == "oh":
        flags.append("formal_reagent_not_equilibrium_constituent")
    if sid == "h2o2":
        flags.append("nonplanar_singlet_seed")
    if sid in ("ch", "mal", "gly", "glyzw"):
        flags.append("flexible_torsions")
    if sid in ("na", "cl"):
        flags.append("monatomic_no_optimization")
    rows.append(
        dict(
            id=sid,
            name=name,
            collection="solvent_components" if solvent else "acid_base_components",
            selection="default" if solvent else "optional",
            kind="monatomic_ion" if sum(c.values()) == 1 else "molecule",
            metal="",
            oxidation_state="",
            charge=q,
            formula=hill(c),
            formula_notation=f,
            elements=elements_str(c),
            ligands="",
            coordination_number="",
            multiplicities="1",
            nominal_configuration="",
            starting_geometry="",
            smiles=smi,
            usage=role,
            model_flags=";".join(flags),
        )
    )

# ---- 4.4 bare metal ions --------------------------------------------------------------
BARE = [
    ("ag1", "d10", "1"),
    ("cu2", "d9", "2"),
    ("au1", "d10", "1"),
    ("au3", "d8", "3;1"),
    ("ni2", "d8", "3"),
    ("fe2", "d6", "5"),
    ("fe3", "d5", "6"),
    ("sn2", "5s2", "1"),
    ("sn4", "closed shell", "1"),
    ("al3", "closed shell", "1"),
    ("pb2", "6s2", "1"),
]
for sid, cfg, mult in BARE:
    el = METAL_EL[sid[:2]]
    z = int(sid[2:])
    rows.append(
        dict(
            id=sid,
            name=f"{el}({ {1: 'I', 2: 'II', 3: 'III', 4: 'IV'}[z] }) ion",
            collection="bare_metal_ions",
            selection="default",
            kind="monatomic_ion",
            metal=el,
            oxidation_state=z,
            charge=z,
            formula=el,
            formula_notation=el,
            elements=f"{el}:1",
            ligands="",
            coordination_number=0,
            multiplicities=mult,
            nominal_configuration=cfg,
            starting_geometry="monatomic (no optimization)",
            smiles=f"[{el}+{z if z > 1 else ''}]",
            usage="reference model",
            model_flags="reference_only",
        )
    )

# ---- 4.5 core coordination inventory --------------------------------------------------
CORE = {
    "ag1": (
        "1",
        [
            ("1_cl", "linear one-coordinate seed"),
            ("2_cl", "linear"),
            ("3_cl", "trigonal planar"),
            ("2_wat", "linear"),
            ("4_wat", "tetrahedral"),
            ("1_cl_1_wat", "linear"),
            ("2_cl_2_wat", "tetrahedral"),
        ],
    ),
    "cu2": (
        "2",
        [
            ("1_cl", "one-coordinate diagnostic"),
            ("2_cl", "bent/linear"),
            ("3_cl", "trigonal"),
            ("4_cl", "distorted tetrahedral / square planar"),
            ("4_wat", "square planar / distorted tetrahedral"),
            ("6_wat", "elongated octahedral"),
            ("1_cl_3_wat", "square planar / distorted tetrahedral"),
            ("1_cl_5_wat", "elongated octahedral"),
            ("2_cl_4_wat", "cis/trans elongated octahedral"),
            ("3_cl_1_wat", "distorted tetrahedral / square planar"),
        ],
    ),
    "au1": (
        "1",
        [
            ("1_cl", "one-coordinate"),
            ("2_cl", "linear"),
            ("2_wat", "linear"),
            ("1_cl_1_wat", "linear"),
        ],
    ),
    "au3": (
        "1;3",
        [
            ("3_cl", "T-shaped/trigonal seed"),
            ("4_cl", "square planar"),
            ("4_wat", "square planar"),
            ("1_cl_3_wat", "square planar"),
            ("2_cl_2_wat", "cis/trans square planar"),
            ("3_cl_1_wat", "square planar"),
        ],
    ),
    "ni2": (
        "3",
        [
            ("2_cl", "bent/linear"),
            ("3_cl", "trigonal"),
            ("4_cl", "tetrahedral / square planar", "3;1"),
            ("6_wat", "octahedral"),
            ("1_cl_5_wat", "octahedral"),
            ("2_cl_4_wat", "cis/trans octahedral"),
            ("3_cl_3_wat", "fac/mer octahedral"),
        ],
    ),
    "fe2": ("5;3;1", None),
    "fe3": ("6;4;2", None),
    "sn2": (
        "1",
        [
            ("2_cl", "bent"),
            ("3_cl", "trigonal pyramidal"),
            ("4_cl", "seesaw/distorted"),
            ("3_wat", "trigonal pyramidal"),
            ("4_wat", "hemidirected"),
            ("1_cl_2_wat", "trigonal pyramidal"),
            ("2_cl_2_wat", "hemidirected"),
        ],
    ),
    "sn4": (
        "1",
        [
            ("4_cl", "tetrahedral"),
            ("5_cl", "trigonal bipyramidal / square pyramidal"),
            ("6_cl", "octahedral"),
            ("6_wat", "octahedral"),
            ("2_cl_4_wat", "cis/trans octahedral"),
            ("4_cl_2_wat", "cis/trans octahedral"),
            ("5_cl_1_wat", "octahedral"),
        ],
    ),
    "al3": (
        "1",
        [
            ("3_cl", "trigonal planar"),
            ("4_cl", "tetrahedral"),
            ("6_wat", "octahedral"),
            ("1_cl_5_wat", "octahedral"),
            ("2_cl_4_wat", "cis/trans octahedral"),
            ("3_cl_3_wat", "fac/mer octahedral"),
        ],
    ),
    "pb2": (
        "1",
        [
            ("2_cl", "bent"),
            ("3_cl", "trigonal pyramidal"),
            ("4_cl", "hemidirected / distorted tetrahedral"),
            ("4_wat", "hemidirected"),
            ("6_wat", "hemidirected / octahedral"),
            ("1_cl_3_wat", "hemidirected"),
            ("2_cl_4_wat", "distorted octahedral"),
        ],
    ),
}
FE = [
    ("2_cl", "bent/linear"),
    ("3_cl", "trigonal"),
    ("4_cl", "tetrahedral"),
    ("6_wat", "octahedral"),
    ("1_cl_5_wat", "octahedral"),
    ("2_cl_4_wat", "cis/trans octahedral"),
    ("3_cl_3_wat", "fac/mer octahedral"),
]
CORE["fe2"] = ("5;3;1", FE)
CORE["fe3"] = ("6;4;2", FE)

# ---- 4.6 optional organic coordination ------------------------------------------------
OPT = [
    ("cu2_1_ox_2_wat", 0, "2", "square planar / distorted tetrahedral", 4),
    ("cu2_2_ox", -2, "2", "square planar", 4),
    ("ni2_1_ox_4_wat", 0, "3", "octahedral", 6),
    ("fe2_1_ox_4_wat", 0, "5;3;1", "octahedral", 6),
    ("fe3_2_ox_2_wat", -1, "6;4;2", "octahedral", 6),
    ("al3_2_ox_2_wat", -1, "1", "octahedral", 6),
    ("pb2_1_ox_2_wat", 0, "1", "hemidirected", 4),
    ("sn4_2_ox_2_wat", 0, "1", "octahedral", 6),
    ("cu2_1_mal2_2_wat", 0, "2", "square planar / distorted tetrahedral", 4),
    ("ni2_1_mal2_4_wat", 0, "3", "octahedral", 6),
    ("fe3_1_mal2_4_wat", 1, "6;4;2", "octahedral", 6),
    ("pb2_1_mal2_2_wat", 0, "1", "hemidirected", 4),
    ("cu2_1_glym_2_wat", 1, "2", "square planar", 4),
    ("cu2_2_glym", 0, "2", "square planar", 4),
    ("ni2_1_glym_4_wat", 1, "3", "octahedral", 6),
    ("ag1_1_form_1_wat", 0, "1", "linear monodentate", 2),
    ("cu2_2_form_2_wat", 0, "2", "square planar monodentate", 4),
    ("ni2_2_form_4_wat", 0, "3", "octahedral monodentate", 6),
    ("cu2_1_cl_1_glym_1_wat", 0, "2", "square planar", 4),
    ("ni2_2_cl_1_mal2_2_wat", -2, "3", "octahedral", 6),
    ("fe3_2_cl_1_ox_2_wat", -1, "6;4;2", "octahedral", 6),
]


def ligands_of(sid):
    parts = sid.split("_")
    return [(parts[i + 1], int(parts[i])) for i in range(1, len(parts), 2)]


def notation(el, ligs):
    s = el
    for lid, n in ligs:
        if lid == "cl":
            s += f"Cl{n}"
        elif lid == "wat":
            s += f"(H2O){n}"
        else:
            s += f"({lid}){n}"
    return s


def charge_label(q):
    if q == 0:
        return ""
    return (str(abs(q)) if abs(q) > 1 else "") + ("+" if q > 0 else "-")


def complex_row(sid, mults, geom, collection, selection, expected_charge=None, expected_cn=None):
    metal_key = sid.split("_")[0]
    el = METAL_EL[metal_key[:2]]
    z = int(metal_key[2:])
    ligs = ligands_of(sid)
    c = Counter({el: 1})
    q = z
    cn = 0
    for lid, n in ligs:
        f, lq, dent, _ = LIGANDS[lid]
        for k, v in parse(f).items():
            c[k] += v * n
        q += lq * n
        cn += dent * n
    if expected_charge is not None:
        assert q == expected_charge, (sid, q, expected_charge)
    if expected_cn is not None:
        assert cn == expected_cn, (sid, cn, expected_cn)
    flags = []
    if cn == 1:
        flags.append("diagnostic_low_coordinate")
    if metal_key == "cu2":
        flags.append("jahn_teller_alternatives")
    has_wat = any(lid == "wat" for lid, _ in ligs)
    if has_wat and (metal_key == "au3" or (metal_key in ("sn4", "al3") and q >= 2)):
        flags.append("hydrolysis_or_ligand_loss_risk")
    if abs(q) >= 3:
        flags.append("highly_charged_isolated_model")
    return dict(
        id=sid,
        name=f"[{notation(el, ligs)}]{charge_label(q)}",
        collection=collection,
        selection=selection,
        kind="metal_complex",
        metal=el,
        oxidation_state=z,
        charge=q,
        formula=hill(c),
        formula_notation=notation(el, ligs),
        elements=elements_str(c),
        ligands=";".join(f"{lid}:{n}" for lid, n in ligs),
        coordination_number=cn,
        multiplicities=mults,
        nominal_configuration="",
        starting_geometry=geom,
        smiles="",
        usage="",
        model_flags=";".join(flags),
    )


for metal_key, (mults, entries) in CORE.items():
    for e in entries:
        suffix, geom = e[0], e[1]
        m = e[2] if len(e) > 2 else mults
        lids = {lid for lid, _ in ligands_of(f"{metal_key}_{suffix}")}
        coll = (
            "metal_chloride_water_complexes"
            if lids == {"cl", "wat"}
            else "metal_chloride_complexes"
            if lids == {"cl"}
            else "hydrated_metal_ions"
        )
        rows.append(complex_row(f"{metal_key}_{suffix}", m, geom, coll, "default"))

for sid, q, mults, geom, cn in OPT:
    coll = "metal_chloride_hbd_complexes" if "_cl_" in sid else "metal_hbd_complexes"
    rows.append(complex_row(sid, mults, geom, coll, "optional", q, cn))

# sanity on spec charges for core rows (z - n_cl)
for r in rows:
    if r["collection"] in (
        "metal_chloride_complexes",
        "hydrated_metal_ions",
        "metal_chloride_water_complexes",
    ):
        ncl = dict((a, b) for a, b in ligands_of(r["id"])).get("cl", 0)
        assert r["charge"] == r["oxidation_state"] - ncl

FIELDS = [
    "id",
    "name",
    "collection",
    "selection",
    "kind",
    "metal",
    "oxidation_state",
    "charge",
    "formula",
    "formula_notation",
    "elements",
    "ligands",
    "coordination_number",
    "multiplicities",
    "nominal_configuration",
    "starting_geometry",
    "smiles",
    "usage",
    "model_flags",
]
with open(OUT / "species.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, FIELDS, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

# ---- ligands -----------------------------------------------------------------------------
with open(OUT / "ligands.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(
        [
            "id",
            "species_id",
            "name",
            "formula",
            "charge",
            "denticity",
            "donor_atoms",
            "binding_note",
        ]
    )
    donors = {"cl": "Cl", "ox": "O,O", "mal2": "O,O", "glym": "N,O", "form": "O", "wat": "O"}
    for lid in LIGAND_ORDER:
        f, q, d, name = LIGANDS[lid]
        note = {
            "ox": "bidentate seed",
            "mal2": "bidentate seed",
            "glym": "bidentate N,O seed",
            "form": "monodentate in initial library",
            "wat": "O toward metal",
            "cl": "",
        }[lid]
        w.writerow([lid, lid, name, f, q, d, donors[lid], note])

# ---- 4.7 salts ------------------------------------------------------------------------------
metal_rows = [r for r in rows if r["metal"]]
with open(OUT / "salts.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["salt_id", "metal_species", "components", "metal_species_charge", "selection"])
    for r in metal_rows:
        q = r["charge"]
        comp = [(r["id"], 1)]
        if q > 0:
            comp.append(("cl", q))
        elif q < 0:
            comp.append(("ch", -q))
        w.writerow(
            [f"salt_{r['id']}", r["id"], ";".join(f"{a}:{b}" for a, b in comp), q, r["selection"]]
        )

# ---- 9.8.1 reactions ---------------------------------------------------------------------
HYD_REF = {
    "ag1": "ag1_4_wat",
    "cu2": "cu2_6_wat",
    "au1": "au1_2_wat",
    "au3": "au3_4_wat",
    "ni2": "ni2_6_wat",
    "fe2": "fe2_6_wat",
    "fe3": "fe3_6_wat",
    "sn2": "sn2_4_wat",
    "sn4": "sn4_6_wat",
    "al3": "al3_6_wat",
    "pb2": "pb2_6_wat",
}
REF_WAT = {k: int(v.split("_")[1]) for k, v in HYD_REF.items()}
rx = []


def fmt(side):
    return ";".join(f"{a}:{b}" for a, b in side)


for r in metal_rows:
    if r["kind"] != "metal_complex":
        continue
    mk = r["id"].split("_")[0]
    ligs = ligands_of(r["id"])
    if r["selection"] == "default":
        role = "core candidate"
    else:
        role = (
            "optional mixed organic"
            if r["collection"] == "metal_chloride_hbd_complexes"
            else "optional organic"
        )
    rx.append((f"formation_{r['id']}", [(mk, 1)] + ligs, [(r["id"], 1)], role))
    lids = {lid for lid, _ in ligs}
    if r["selection"] == "default" and lids == {"cl", "wat"}:
        d = dict(ligs)
        rx.append(
            (
                f"exchange_{r['id']}",
                [(HYD_REF[mk], 1), ("cl", d["cl"])],
                [(r["id"], 1), ("wat", REF_WAT[mk] - d["wat"])],
                "core candidate",
            )
        )

AB = [
    ("oxalic_1", [("oxa", 1), ("wat", 1)], [("hoxa", 1), ("h3o", 1)]),
    ("oxalic_2", [("hoxa", 1), ("wat", 1)], [("ox", 1), ("h3o", 1)]),
    ("malonic_1", [("mal", 1), ("wat", 1)], [("hmal", 1), ("h3o", 1)]),
    ("malonic_2", [("hmal", 1), ("wat", 1)], [("mal2", 1), ("h3o", 1)]),
    ("formic_1", [("for", 1), ("wat", 1)], [("form", 1), ("h3o", 1)]),
    ("glycine_1", [("glyp", 1), ("wat", 1)], [("glyzw", 1), ("h3o", 1)]),
    ("glycine_2", [("glyzw", 1), ("wat", 1)], [("glym", 1), ("h3o", 1)]),
    ("glycine_tautomer", [("gly", 1)], [("glyzw", 1)]),
    ("water_neutralization", [("h3o", 1), ("oh", 1)], [("wat", 2)]),
    ("malonic_base_1", [("mal", 1), ("oh", 1)], [("hmal", 1), ("wat", 1)]),
    ("malonic_base_2", [("hmal", 1), ("oh", 1)], [("mal2", 1), ("wat", 1)]),
    ("glycine_base", [("glyzw", 1), ("oh", 1)], [("glym", 1), ("wat", 1)]),
    ("glycine_protonation", [("glyzw", 1), ("h3o", 1)], [("glyp", 1), ("wat", 1)]),
]
for rid, a, b in AB:
    rx.append((rid, a, b, "optional acid/base"))

# order: formation/exchange per metal for core (spec order), then optional organic, then acid/base
core = [x for x in rx if x[3] == "core candidate"]
org = [x for x in rx if x[3].startswith("optional") and "acid" not in x[3]]
ab = [x for x in rx if x[3] == "optional acid/base"]
with open(OUT / "reactions.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["reaction_id", "reactants", "products", "role", "execution"])
    for rid, a, b, role in core + org + ab:
        w.writerow([rid, fmt(a), fmt(b), role, "opt-in"])

print(len(rows), len(metal_rows), len(core), len(org), len(ab), len(core + org + ab))
