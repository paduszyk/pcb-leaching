"""Robustness of results to the metal COSMO radius.

Two configurations (choose with the first argument; default ``mr``):

``mr`` (production metal radii, user decision 2026-12-07):
  P     production-mr   production, kalvoda radii, geometry optimized with them (BP_TZVP_MR)
  R0    radius-mr0      single point on the production geometry, vendor radii
  R10   radius-mr10     same single point, kalvoda_m10 radii
  RP10  radius-mrp10    same single point, kalvoda_p10 radii
  All four share one geometry per species; a result is robust when it has the same sign in all
  four and |value| > RT in each. SCF check: for exposed species the COSMO energy rises with the
  radius, so E(R10) < E(P) < E(RP10) is expected; a species that breaks this order by more
  than 0.5 kJ/mol, or a covered species whose bracket energies differ from P by more than
  0.5 kJ/mol beyond the cavity effect, is flagged and its reactions are not counted as robust.

``kr`` (sensitivity study of 2026-12-05, vendor radii in production):
  P     initial-screening   production, vendor radii
  KR0   radius-kr0          single point on the production geometry, vendor radii (control)
  KR    radius-kr           same single point, kalvoda radii
  KR10  radius-kr10         same single point, kalvoda_m10 radii
  KR0 vs P isolates SCF-path effects; the radius family is KR0/KR/KR10.

Writes library/analysis/radius_robustness[_mr]_*.csv.
Run from the project root:  python tools/metal_radius_robustness.py [mr|kr]
"""

import collections
import csv
import itertools
import json
import statistics
import sys
from pathlib import Path

MODE = sys.argv[1] if len(sys.argv) > 1 else "mr"
if MODE == "kr":
    RUNS = {"P": "initial-screening", "KR0": "radius-kr0", "KR": "radius-kr", "KR10": "radius-kr10"}
    LEVELS = {"P": "BP_TZVP", "KR0": "BP_TZVP_KR0", "KR": "BP_TZVP_KR", "KR10": "BP_TZVP_KR10"}
    FAMILY = ("KR0", "KR", "KR10")
    CONTROL, MAIN, SUFFIX, EXPOSURE_LEVEL = "KR0", "KR", "", "BP_TZVP"
elif MODE == "mr":
    RUNS = {"P": "production-mr", "R0": "radius-mr0", "R10": "radius-mr10", "RP10": "radius-mrp10"}
    LEVELS = {
        "P": "BP_TZVP_MR",
        "R0": "BP_TZVP_MR0",
        "R10": "BP_TZVP_MR10",
        "RP10": "BP_TZVP_MRP10",
    }
    FAMILY = ("P", "R0", "R10", "RP10")
    CONTROL, MAIN, SUFFIX, EXPOSURE_LEVEL = None, "P", "_mr", "BP_TZVP_MR"
else:
    raise SystemExit("usage: metal_radius_robustness.py [mr|kr]")
MED = ["s01_oxa.reported", "s02_mal.reported", "s03_mal_gly_naoh.reported"]
ALL_MED = MED + ["s04_for.reported"]
HARTREE = 2625.4996
OUT = Path("library/analysis")


def rt(medium):
    return 8.314462618e-3 * (333.15 if medium.startswith("s04") else 353.15)


def transfers(run):
    d = {}
    for r in csv.DictReader(open(f"runs/{run}/cosmo-rs/extracted/transfer_gibbs_energies.csv")):
        if r["delta_tr_mu_kj_mol"]:
            d[(r["species_id"], r["medium_id"])] = float(r["delta_tr_mu_kj_mol"])
    return d


def reactions(run):
    d = {}
    for r in csv.DictReader(open(f"runs/{run}/cosmo-rs/extracted/reaction_solvation.csv")):
        v = r["delta_r_solv_plus_ligands_kj_mol"]
        if v:
            d[(r["reaction_id"], r["medium_id"])] = float(v)
    return d


T = {k: transfers(v) for k, v in RUNS.items()}
R = {k: reactions(v) for k, v in RUNS.items()}
E = {k: json.load(open(f"library/cosmo/{lv}/manifest.json"))["entries"] for k, lv in LEVELS.items()}
lib = {r["id"]: r for r in csv.DictReader(open("src/pcb_leaching/definitions/species.csv"))}
exposure = {
    r["species_id"]: r
    for r in csv.DictReader(open(OUT / "metal_exposure.csv"))
    if r["level"] == EXPOSURE_LEVEL
}
metal_species = sorted(s for s in E[FAMILY[-1]] if lib[s]["metal"] and s in E["P"])

# --- 1. SCF-state check ----------------------------------------------------------------------
scf = {}
if MODE == "kr":
    for s in sorted(E["KR0"]):
        if s in E["P"]:
            scf[s] = (E["KR0"][s]["energy_hartree"] - E["P"][s]["energy_hartree"]) * HARTREE
    scf_flag = {s for s, d in scf.items() if abs(d) > 0.5}
    print("SCF control: species with |E(KR0) - E(P)| > 0.5 kJ/mol:")
    for s in sorted(scf_flag, key=lambda s: -abs(scf[s])):
        d_kr = (E["KR"][s]["energy_hartree"] - E["P"][s]["energy_hartree"]) * HARTREE
        d_kr10 = (E["KR10"][s]["energy_hartree"] - E["P"][s]["energy_hartree"]) * HARTREE
        print(f"  {s:20s} KR0 {scf[s]:8.2f}  KR {d_kr:8.2f}  KR10 {d_kr10:8.2f}")
    nonmetal = [
        abs(T["KR0"][k] - T["P"][k]) for k in T["KR0"] if k in T["P"] and not lib[k[0]]["metal"]
    ]
    print(f"non-metal transfer |KR0 - P| max {max(nonmetal):.3f} kJ/mol")
else:
    # Energy order with the radius at one geometry: m10 < kalvoda (P) < p10. A break of the
    # order by more than 0.5 kJ/mol marks another SCF solution in one of the single points.
    scf_flag = set()
    for s in sorted(E["R10"]):
        if s not in E["P"] or s not in E["RP10"]:
            continue
        e10, ep, ep10 = (E[k][s]["energy_hartree"] * HARTREE for k in ("R10", "P", "RP10"))
        scf[s] = (round(ep - e10, 3), round(ep10 - ep, 3))
        if lib[s]["metal"] and (ep - e10 < -0.5 or ep10 - ep < -0.5):
            scf_flag.add(s)
    print("SCF check: species breaking E(m10) <= E(P) <= E(p10) by > 0.5 kJ/mol:")
    for s in sorted(scf_flag):
        print(f"  {s:20s} E(P)-E(m10) {scf[s][0]:8.2f}  E(p10)-E(P) {scf[s][1]:8.2f}")
    nonmetal = [
        abs(T[k][x] - T["P"][x])
        for k in ("R0", "R10", "RP10")
        for x in T[k]
        if x in T["P"] and not lib[x[0]]["metal"]
    ]
    print(f"non-metal transfer |bracket - P| max {max(nonmetal):.3f} kJ/mol")


# --- 2. preferred medium per metal species ---------------------------------------------------
def best(k, s):
    v = [(T[k].get((s, m)), m.split(".")[0]) for m in MED]
    if any(x[0] is None for x in v):
        return None
    v.sort()
    return v[0][1], v[1][0] - v[0][0]


rows_pref = []
agree = collections.Counter()
for s in metal_species:
    b = {k: best(k, s) for k in RUNS}
    if any(x is None for x in b.values()):
        continue
    q = int(lib[s]["charge"])
    cls = "cation" if q > 0 else "anion" if q < 0 else "neutral"
    same = len({b[k][0] for k in RUNS}) == 1
    agree[(cls, same)] += 1
    rows_pref.append(
        [s, q, exposure.get(s, {}).get("class"), s in scf_flag]
        + [b[k][0] for k in RUNS]
        + [round(b[k][1], 2) for k in RUNS]
    )
print(f"\npreferred medium identical in {'/'.join(RUNS)}:", dict(sorted(agree.items())))
for r in rows_pref:
    if len(set(r[4:8])) > 1:
        print("  changed", r[0], "q", r[1], r[2], "scf" if r[3] else "", r[4:8], "margins", r[8:])

# --- 3. same-metal exchange order ------------------------------------------------------------
ok = collections.Counter()
rows_ex = []
for rid in sorted({r for r, _ in R[FAMILY[-1]]}):
    orders = {}
    for k in RUNS:
        v = [(R[k].get((rid, m)), m.split(".")[0]) for m in MED]
        if any(x[0] is None for x in v):
            break
        orders[k] = tuple(m for _, m in sorted(v))
    else:
        same = len(set(orders.values())) == 1
        ok[same] += 1
        rows_ex.append([rid, same] + ["<".join(orders[k]) for k in RUNS])
        if not same:
            print("  exchange order differs:", rid, orders)
print(f"same-metal exchange order identical in {'/'.join(RUNS)}:", dict(ok))


# --- 4. cross-metal exchange, DES minus water ------------------------------------------------
# A-X + B-Y -> A-Y + B-X, X the more chlorinated form: value = dchl(B) - dchl(A), where
# dchl(M) = dtr(M-X) - dtr(M-Y) (negative: the DES favours M's chloro form more than water
# does). Negative value: B shifts toward its chloro form more than A does.
def ligset(s):
    return s.split("_", 1)[1] if "_" in s else ""


def ncl(suffix):
    p = suffix.split("_")
    return sum(int(p[i]) for i in range(0, len(p) - 1, 2) if p[i + 1] == "cl")


have = {s for s in metal_species if all((s, m) in T[k] for k in FAMILY for m in ALL_MED)}
by_metal = collections.defaultdict(set)
for s in have:
    by_metal[s.split("_")[0]].add(ligset(s))
pairs_out = []
for a, b in itertools.combinations(sorted(by_metal), 2):
    common = sorted(by_metal[a] & by_metal[b])
    for x, y in itertools.permutations(common, 2):
        if ncl(x) <= ncl(y):
            continue
        sp = [
            f"{a}_{x}" if x else a,
            f"{b}_{y}" if y else b,
            f"{a}_{y}" if y else a,
            f"{b}_{x}" if x else b,
        ]
        for m in ALL_MED:
            vals = {}
            for k in RUNS:
                try:
                    vals[k] = (
                        T[k][(sp[2], m)] + T[k][(sp[3], m)] - T[k][(sp[0], m)] - T[k][(sp[1], m)]
                    )
                except KeyError:
                    vals[k] = None
            fam = [vals[k] for k in FAMILY]
            covered = all(exposure.get(s, {}).get("class") == "covered" for s in sp)
            flagged = any(s in scf_flag for s in sp)
            # A species whose control single point lands on another SCF solution has no
            # well-defined radius effect: its reactions are never counted as robust.
            robust = (
                not flagged and len({v > 0 for v in fam}) == 1 and all(abs(v) > rt(m) for v in fam)
            )
            pairs_out.append(
                [a, b, x, y, m.split(".")[0]]
                + [None if vals[k] is None else round(vals[k], 2) for k in RUNS]
                + [robust, covered, flagged]
            )
IDX = {k: 5 + i for i, k in enumerate(RUNS)}
IDX.update({"robust": 5 + len(RUNS), "covered": 6 + len(RUNS), "scf": 7 + len(RUNS)})
print(
    f"\ncross-metal values: {len(pairs_out)}, robust {sum(r[IDX['robust']] for r in pairs_out)},"
    f" excluded for SCF state {sum(r[IDX['scf']] for r in pairs_out)}"
)
summary = collections.defaultdict(list)
for r in pairs_out:
    summary[(r[0], r[1])].append(r)
print(f"{'metal pair':12s} {'n':>4s} {'robust':>6s}  robust signs (-: second metal more chloro)")
for (a, b), rs in sorted(summary.items()):
    rob = [r for r in rs if r[IDX["robust"]]]
    signs = collections.Counter("-" if r[IDX[MAIN]] < 0 else "+" for r in rob)
    med = statistics.median(r[IDX[MAIN]] for r in rs if r[IDX[MAIN]] is not None)
    print(f"{a + '/' + b:12s} {len(rs):4d} {len(rob):6d}  {dict(signs)}  median {MAIN} {med:6.1f}")

OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / f"radius_robustness{SUFFIX}_preferred_medium.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(
        ["species_id", "charge", "exposure", "scf_flag"]
        + [f"best_{k}" for k in RUNS]
        + [f"margin_{k}" for k in RUNS]
    )
    w.writerows(rows_pref)
with open(OUT / f"radius_robustness{SUFFIX}_exchange_order.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["reaction_id", "identical"] + [f"order_{k}" for k in RUNS])
    w.writerows(rows_ex)
with open(OUT / f"radius_robustness{SUFFIX}_cross_metal.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(
        ["metal_a", "metal_b", "form_x", "form_y", "medium"]
        + list(RUNS)
        + ["robust", "all_covered", "scf_flag"]
    )
    w.writerows(pairs_out)
with open(OUT / f"radius_robustness{SUFFIX}_scf_control.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    if MODE == "kr":
        w.writerow(["species_id", "dE_KR0_minus_P_kj_mol", "flag"])
        w.writerows([[s, round(d, 3), s in scf_flag] for s, d in sorted(scf.items())])
    else:
        w.writerow(["species_id", "dE_P_minus_m10_kj_mol", "dE_p10_minus_P_kj_mol", "flag"])
        w.writerows([[s, d[0], d[1], s in scf_flag] for s, d in sorted(scf.items())])
print(f"written: {OUT}/radius_robustness{SUFFIX}_*.csv")
