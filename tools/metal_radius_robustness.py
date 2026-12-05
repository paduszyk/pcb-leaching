"""Metal-radius extension, R5 (first pass): robustness of results to the metal COSMO radius.

Compares the production run (initial-screening, vendor radii) with radius-kr and radius-kr10
(transfer_gibbs_energies.csv and reaction_solvation.csv of each run):
  1. the preferred medium (S01/S02/S03, 353.15 K) of each metal species;
  2. the medium order of every same-metal exchange reaction;
  3. cross-metal exchange reactions A-X + B-Y -> A-Y + B-X, DES minus water, from transfer
     energies (gas-phase terms cancel). Robust = same sign in all three radius sets and |value|
     above RT in each.
Writes library/analysis/cross_metal_exchange.csv. Read only otherwise. Run from the project root:
    python tools/metal_radius_robustness.py
"""

import collections
import csv
import itertools

RUNS = {"P": "initial-screening", "KR": "radius-kr", "KR10": "radius-kr10"}


def tr(run):
    d = {}
    for r in csv.DictReader(open(f"runs/{run}/cosmo-rs/extracted/transfer_gibbs_energies.csv")):
        if r["delta_tr_mu_kj_mol"]:
            d[(r["species_id"], r["medium_id"])] = float(r["delta_tr_mu_kj_mol"])
    return d


def rx(run):
    d = {}
    for r in csv.DictReader(open(f"runs/{run}/cosmo-rs/extracted/reaction_solvation.csv")):
        v = r["delta_r_solv_plus_ligands_kj_mol"]
        if v:
            d[(r["reaction_id"], r["medium_id"])] = float(v)
    return d


T = {k: tr(v) for k, v in RUNS.items()}
R = {k: rx(v) for k, v in RUNS.items()}
kr_species = {s for s, _ in T["KR"]}
lib = {}
for r in csv.DictReader(open("src/pcb_leaching/definitions/species.csv")):
    lib[r["id"]] = r
exp = {
    r["species_id"]: r["class"]
    for r in csv.DictReader(open("library/analysis/metal_exposure.csv"))
    if r["level"] == "BP_TZVP"
}
MED = ["s01_oxa.reported", "s02_mal.reported", "s03_mal_gly_naoh.reported"]
# 1. preferred medium per metal species
agree = collections.Counter()
changes = []
for s in sorted(kr_species):
    if not lib[s]["metal"]:
        continue
    best = {}
    for k in T:
        v = [(T[k].get((s, m)), m) for m in MED]
        if any(x[0] is None for x in v):
            break
        v.sort()
        best[k] = (v[0][1].split(".")[0], round(v[1][0] - v[0][0], 2))
    else:
        same = best["P"][0] == best["KR"][0] == best["KR10"][0]
        agree[
            (
                int(lib[s]["charge"]) > 0
                and "cation"
                or int(lib[s]["charge"]) < 0
                and "anion"
                or "neutral",
                same,
            )
        ] += 1
        if not same:
            changes.append((s, lib[s]["charge"], exp.get(s), best))
print("preferred medium same in all 3:", dict(agree))
for c in changes:
    print("  changed", c)
# 2. exchange reaction order S01/S02/S03
ok = collections.Counter()
bad = []
rids = sorted({r for r, _ in R["KR"]})
for rid in rids:
    orders = {}
    for k in R:
        v = [(R[k].get((rid, m)), m.split(".")[0]) for m in MED]
        if any(x[0] is None for x in v):
            orders = None
            break
        orders[k] = tuple(m for _, m in sorted(v))
    if not orders:
        continue
    same = orders["P"] == orders["KR"] == orders["KR10"]
    ok[same] += 1
    if not same:
        bad.append((rid, orders))
print("exchange order identical P/KR/KR10:", dict(ok))
for b in bad:
    print("  ", b)
# 3. cross-metal exchange: A_X + B_Y -> A_Y + B_X  DES minus water = sum nu dtr
pairs = [
    ("_4_cl", "_6_wat"),
    ("_2_cl", "_6_wat"),
    ("_4_cl", "_2_cl"),
    ("_2_cl_4_wat", "_6_wat"),
    ("_3_cl_3_wat", "_6_wat"),
]
metals = ["cu2", "fe2", "ni2", "pb2", "sn2"]
out = []
for X, Y in pairs:
    for a, b in itertools.combinations(metals, 2):
        sp = [a + X, b + Y, a + Y, b + X]
        if not all(s in kr_species for s in sp):
            continue
        for m in MED + ["s04_for.reported"]:
            vals = {}
            for k in T:
                try:
                    vals[k] = (
                        T[k][(a + Y, m)] + T[k][(b + X, m)] - T[k][(a + X, m)] - T[k][(b + Y, m)]
                    )
                except KeyError:
                    vals = None
                    break
            if not vals:
                continue
            cov = all(exp.get(s) == "covered" for s in sp)
            rt = 8.314462618e-3 * (333.15 if "s04" in m else 353.15)
            signs = {v > 0 for v in vals.values()}
            robust = len(signs) == 1 and all(abs(v) > rt for v in vals.values())
            out.append(
                (
                    f"{a}{X}+{b}{Y}->{a}{Y}+{b}{X}",
                    m.split(".")[0],
                    {k: round(v, 1) for k, v in vals.items()},
                    cov,
                    robust,
                )
            )
print("cross-metal reactions:", len(out), "robust", sum(o[4] for o in out))
for o in out:
    print(" ", "R" if o[4] else "-", "cov" if o[3] else "   ", o[0], o[1], o[2])
with open("library/analysis/cross_metal_exchange.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(
        ["reaction", "medium", "production", "kalvoda", "kalvoda_m10", "all_covered", "robust"]
    )
    for o in out:
        w.writerow([o[0], o[1], o[2]["P"], o[2]["KR"], o[2]["KR10"], o[3], o[4]])
print("written: library/analysis/cross_metal_exchange.csv")
