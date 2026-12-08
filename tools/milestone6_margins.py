"""Milestone 6: thermodynamic leaching margins, leaching score and flags.

Reads the extracted COSMO-RS results of the production run and the three radius-bracket runs
(the same variants as tools/metal_radius_robustness.py, mode ``mr``), the reference aqueous
data (src/pcb_leaching/definitions/redox_reference.yaml) and the client inputs
(configs/m6-client-inputs.yaml). Starts no native program.

Writes library/analysis/m6_*.csv. Run from the project root:

    uv run python tools/milestone6_margins.py

Definitions: src/pcb_leaching/thermodynamics/oxidative.py and docs/milestone-6-plan.md.
"""

from __future__ import annotations

import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path

import yaml

from pcb_leaching.compositions.resolver import CompositionResolver, load_catalog
from pcb_leaching.library.loader import load_library
from pcb_leaching.thermodynamics import oxidative as ox

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "library" / "analysis"
REFERENCE = ROOT / "src" / "pcb_leaching" / "definitions" / "redox_reference.yaml"
CLIENT = ROOT / "configs" / "m6-client-inputs.yaml"
RUNS = {"P": "production-mr", "R0": "radius-mr0", "R10": "radius-mr10", "RP10": "radius-mrp10"}
LEVELS = {"P": "BP_TZVP_MR", "R0": "BP_TZVP_MR0", "R10": "BP_TZVP_MR10", "RP10": "BP_TZVP_MRP10"}
MEDIA = {
    "s01_oxa": 353.15,
    "s02_mal": 353.15,
    "s03_mal_gly_naoh": 353.15,
    "s04_for": 333.15,
}
S03_SCENARIO = "neutralization_zwitterion"  # the production composition of S03
ETA0_V = 0.10  # per-electron uncertainty scale; used only for the near-threshold marker
HIGH_CHARGE = {"al3", "fe3", "sn4", "au3"}
NOT_EVALUATED = "not evaluated"


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(name: str, rows: list[dict]) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise SystemExit(f"{name}: no rows")
    fields = list(rows[0])
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    with (OUT / name).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: _fmt(v) for k, v in r.items()})
    print(f"wrote {OUT / name} ({len(rows)} rows)")


def _fmt(v):
    if isinstance(v, float):
        return f"{v:.6g}"
    return v


def fnum(s: str | None) -> float | None:
    return float(s) if s not in (None, "") else None


class Variant:
    """The extracted COSMO-RS quantities of one run, indexed for Milestone 6."""

    def __init__(self, key: str):
        self.key, self.level = key, LEVELS[key]
        base = ROOT / "runs" / RUNS[key] / "cosmo-rs" / "extracted"
        self.mu: dict[tuple[str, str], tuple[float, float]] = {}
        for r in read_csv(base / "chemical_potentials.csv"):
            if r["level"] != self.level or r["job_kind"] != "affinity":
                continue
            if r["property"] != "mu_pseudo" or r["concentration"] not in (
                "finite",
                "infinite_dilution",
            ):
                continue
            self.mu[(r["medium_id"], r["species_id"])] = (
                float(r["value"]),
                float(r["mole_fraction"]),
            )
        self.transfer = {
            (r["species_id"], r["medium_id"]): float(r["delta_tr_mu_kj_mol"])
            for r in read_csv(base / "transfer_gibbs_energies.csv")
            if r["level"] == self.level and r["delta_tr_mu_kj_mol"]
        }
        self.salt_transfer = {
            (r["salt_id"], r["medium_id"]): float(r["delta_tr_mu_salt_kj_mol"])
            for r in read_csv(base / "salt_transfer_gibbs_energies.csv")
            if r["level"] == self.level and r["delta_tr_mu_salt_kj_mol"]
        }
        self.exchange: dict[tuple[str, str], tuple[float, str]] = {}
        for r in read_csv(base / "reaction_solvation.csv"):
            if r["level"] != self.level or not r["delta_r_solv_plus_ligands_kj_mol"]:
                continue
            self.exchange[(r["product_form"], r["medium_id"])] = (
                float(r["delta_r_solv_plus_ligands_kj_mol"]),
                r["medium_status"],
            )


def medium_id(fid: str) -> str:
    return f"{fid}.reported"


def water_ref(t: float) -> str:
    return f"ref_water@{t:.2f}K"


def compositions() -> dict[str, dict]:
    lib, cat = load_library(), load_catalog()
    res = CompositionResolver(cat, lib)
    out = {}
    for fid in MEDIA:
        c = res.resolve(fid, scenario=S03_SCENARIO if fid.startswith("s03") else None)
        n_tot = sum(c.amounts_mol.values())
        out[fid] = {
            "status": c.status,
            "mass_g": c.total_mass_g,
            "n_total": n_tot,
            "m_avg_kg_mol": c.total_mass_g / n_tot / 1000.0,
            "h2o2_mol_per_kg": c.amounts_mol.get("h2o2", 0.0) / c.total_mass_g * 1000.0,
        }
    return out


def medium_oxidant(v: Variant, ref: dict, client: dict, comp: dict) -> list[dict]:
    rows = []
    mw = ref["molar_mass_water_kg_mol"]
    for fid, t in MEDIA.items():
        med, wref = medium_id(fid), water_ref(t)
        mu_h, x_h = v.mu[(med, "h2o2")]
        mu_w, x_w = v.mu[(med, "wat")]
        a_h2o2 = ox.activity_from_mu(
            mu_h, x_h, v.mu[(wref, "h2o2")][0], t, molal_reference=True, molar_mass_water=mw
        )
        a_w = ox.activity_from_mu(mu_w, x_w, v.mu[(wref, "wat")][0], t, molal_reference=False)
        e0, tc = ox.value_at(ref["oxidant"]["e0_v"], t)
        ph = client["ph_operational"][fid]
        dph = client["ph_uncertainty"]
        rows.append(
            {
                "variant": v.key,
                "level": v.level,
                "medium": fid,
                "temperature_k": t,
                "composition_status": comp[fid]["status"],
                "ph_operational": ph,
                "a_h2o2_molal": a_h2o2,
                "a_water": a_w,
                "x_cl": v.mu[(med, "cl")][1],
                "e0_h2o2_v": e0,
                "e0_t_corrected": tc,
                "e_ox_v": ox.oxidant_potential(e0, t, a_h2o2, ph, a_w),
                "e_ox_low_v": ox.oxidant_potential(e0, t, a_h2o2, ph + dph, a_w),
                "e_ox_high_v": ox.oxidant_potential(e0, t, a_h2o2, ph - dph, a_w),
            }
        )
    return rows


def margins(v: Variant, ref: dict, oxid: dict[str, dict]) -> list[dict]:
    rows = []
    mw = ref["molar_mass_water_kg_mol"]
    for state, m in ref["metals"].items():
        z, anchor = m["z"], m["anchor"]
        for fid, t in MEDIA.items():
            med = medium_id(fid)
            dtr = v.transfer.get((anchor, med))
            e0, tc = ox.value_at(m["e0_v"], t)
            tc = tc and m.get("e0_t_corrected", True)
            row = {
                "variant": v.key,
                "level": v.level,
                "medium": fid,
                "temperature_k": t,
                "element": m["element"],
                "state": state,
                "z": z,
                "anchor": anchor,
                "e0_aq_v": e0,
                "e0_t_corrected": tc,
                "dtr_anchor_kj_mol": dtr,
            }
            if dtr is None:
                row["status"] = "anchor transfer missing"
                rows.append(row)
                continue
            known_lo, known_hi, gaps_hi = [], [], []
            n_known = n_gap = 0
            beta_t_corrected = True
            for n, entry in m["chloro"].items():
                gs = [
                    v.exchange[(sp, med)][0] for sp in entry["species"] if (sp, med) in v.exchange
                ]
                if not gs:
                    continue
                if entry["log_beta"] is None:
                    n_gap += 1
                    gaps_hi.append(ox.exchange_gibbs(0.0, min(gs), int(n), t, mw))
                    continue
                n_known += 1
                lb, ok = ox.value_at(entry["log_beta"], t)
                beta_t_corrected &= ok
                known_lo.append(ox.exchange_gibbs(lb, max(gs), int(n), t, mw))
                known_hi.append(ox.exchange_gibbs(lb, min(gs), int(n), t, mw))
            alpha_c = ox.side_reaction_coefficient(known_hi, t)
            alpha_lo = ox.side_reaction_coefficient(known_lo, t)
            alpha_hi = ox.side_reaction_coefficient(known_hi + gaps_hi, t)
            e_ox = oxid[fid]["e_ox_v"]
            e_c = ox.formal_potential(e0, dtr, alpha_c, z, t)
            e_lo = ox.formal_potential(e0, dtr, alpha_lo, z, t)  # least complexation: highest E'
            e_hi = ox.formal_potential(e0, dtr, alpha_hi, z, t)
            flags = []
            if state in HIGH_CHARGE:
                flags.append(f"anchor charge {z}+")
            if not tc:
                flags.append("E0 not T-corrected")
            if not beta_t_corrected:
                flags.append("some beta at 298 K")
            if n_gap:
                flags.append(f"{n_gap} chloro n without beta")
            if state == "sn4":
                flags.append("E(Sn4+/Sn2+) source conflict 0.23 V")
            if fid.startswith("s03"):
                flags.append("S03 composition provisional")
            row.update(
                {
                    "n_chloro_with_beta": n_known,
                    "n_chloro_gap": n_gap,
                    "log10_alpha": math.log10(alpha_c),
                    "log10_alpha_low": math.log10(alpha_lo),
                    "log10_alpha_high": math.log10(alpha_hi),
                    "e_formal_v": e_c,
                    "medium_shift_v": e0 - e_c,
                    "e_ox_v": e_ox,
                    "eta_v": e_ox - e_c,
                    "eta_low_v": oxid[fid]["e_ox_low_v"] - e_lo,
                    "eta_high_v": oxid[fid]["e_ox_high_v"] - e_hi,
                    "status": "computed",
                    "reliability": "; ".join(flags),
                }
            )
            rows.append(row)
    return rows


def best_state(rows: list[dict]) -> dict[tuple[str, str, str], dict]:
    """Per (variant, medium, element): the oxidation state with the largest central eta."""
    best: dict[tuple[str, str, str], dict] = {}
    for r in rows:
        if r.get("status") != "computed":
            continue
        k = (r["variant"], r["medium"], r["element"])
        if k not in best or r["eta_v"] > best[k]["eta_v"]:
            best[k] = r
    return best


def element_summary(best: dict, client: dict) -> list[dict]:
    out = []
    keys = sorted({(m, e) for (_, m, e) in best})
    for med, el in keys:
        per = {vk: best[(vk, med, el)] for vk in RUNS if (vk, med, el) in best}
        p = per.get("P")
        if p is None:
            continue
        etas = [r["eta_v"] for r in per.values()]
        lows = [r["eta_low_v"] for r in per.values()]
        highs = [r["eta_high_v"] for r in per.values()]
        eff = (client["efficiency_percent"].get(med) or {}).get(el)
        out.append(
            {
                "medium": med,
                "element": el,
                "state_P": p["state"],
                "eta_P_v": p["eta_v"],
                "eta_min_variants_v": min(etas),
                "eta_max_variants_v": max(etas),
                "eta_range_low_v": min(lows),
                "eta_range_high_v": max(highs),
                "states_same_all_variants": len({r["state"] for r in per.values()}) == 1,
                "n_variants": len(per),
                "favoured_all_variants": all(x > 0 for x in lows),
                "near_threshold": min(lows) < ETA0_V,
                "efficiency_percent": eff,
                "intended_precipitation": el
                in (client.get("intended_precipitation") or {}).get(med, []),
                "reliability_P": p["reliability"],
            }
        )
    return out


def weights(client: dict, ref: dict) -> dict[str, dict[str, float]]:
    wf = client["pcb_mass_fraction_percent"]
    mm = ref["molar_masses_g_mol"]
    mass = {e: wf[e] / sum(wf.values()) for e in wf}
    moles = {e: wf[e] / mm[e] for e in wf}
    s = sum(moles.values())
    return {"mass_fraction": mass, "mole_fraction": {e: moles[e] / s for e in moles}}


def medium_summary(best: dict, client: dict, ref: dict) -> list[dict]:
    out = []
    ws = weights(client, ref)
    for vk in RUNS:
        for med in MEDIA:
            etas = {e: r["eta_v"] for (k, m, e), r in best.items() if k == vk and m == med}
            if not etas:
                continue
            for wname, w in ws.items():
                common = [e for e in w if e in etas]
                wsum = sum(w[e] for e in common)
                low = min(common, key=lambda e: etas[e])
                out.append(
                    {
                        "variant": vk,
                        "medium": med,
                        "weights": wname,
                        "weighted_mean_eta_v": sum(w[e] * etas[e] for e in common) / wsum,
                        "min_eta_v": etas[low],
                        "min_eta_element": low,
                        "metals": len([e for e in w if e in etas]),
                        "missing_metals": ",".join(sorted(set(w) - set(etas))),
                    }
                )
    return out


def flags(
    v: Variant, ref: dict, client: dict, comp: dict, oxid: dict, mrows: list[dict]
) -> list[dict]:
    out = []
    mw = ref["molar_mass_water_kg_mol"]
    alpha = {
        (r["state"], r["medium"]): 10 ** r["log10_alpha"]
        for r in mrows
        if r.get("status") == "computed"
    }
    wf, mm = client["pcb_mass_fraction_percent"], ref["molar_masses_g_mol"]
    sl = client.get("solid_to_liquid_g_pcb_per_kg_liquid")
    for name, sink in ref["chloride_sinks"].items():
        state = sink["metal"]
        el = ref["metals"][state]["element"]
        anchor = ref["metals"][state]["anchor"]
        for fid, t in MEDIA.items():
            med = medium_id(fid)
            st = v.salt_transfer.get((f"salt_{anchor}", med))
            lk298, _ = ox.value_at(sink["log_ksp"], 298.15)
            lk = ox.van_t_hoff(lk298, sink["dh_kj_mol"], t)
            row = {"variant": v.key, "medium": fid, "flag": f"{name} precipitation", "element": el}
            if st is None or (state, fid) not in alpha:
                row["status"] = NOT_EVALUATED + ": transfer or alpha missing"
                out.append(row)
                continue
            s = ox.sink_solubility_molal(
                lk, st, sink["n_cl"], oxid[fid]["x_cl"], alpha[(state, fid)], t, mw
            )
            c_mol_kg = s * mw / comp[fid]["m_avg_kg_mol"]
            eff = (client["efficiency_percent"].get(fid) or {}).get(el) or 100.0
            loading_max = c_mol_kg * mm[el] / (wf[el] / 100.0 * eff / 100.0)
            row.update(
                {
                    "log_ksp_T": lk,
                    "ksp_t_corrected": sink["dh_kj_mol"] is not None,
                    "indicative": sink["indicative"],
                    "solubility_mol_per_kg_liquid": c_mol_kg,
                    "max_pcb_loading_g_per_kg_liquid": loading_max,
                    "status": (
                        "clear: threshold above 1 kg PCB per kg liquid (ideal-solution estimate)"
                        if loading_max > 1000.0
                        else NOT_EVALUATED
                        + ": solid-to-liquid ratio not received (threshold given)"
                        if sl is None
                        else ("fires" if sl > loading_max else "clear")
                    ),
                }
            )
            out.append(row)
    out += oxalate_flags(v, ref, client, comp, oxid, alpha)
    # Oxidant budget
    z_noble = {"Cu": 2, "Ni": 2, "Sn": 2, "Ag": 1, "Au": 3, "Pb": 2}
    z_all = dict(z_noble, Fe=3, Al=3)
    for label, zs in (
        ("H2O2 budget (Cu Ni Sn Ag Au Pb)", z_noble),
        ("H2O2 budget (all metals incl. Fe(III), Al)", z_all),
    ):
        demand = sum(wf[e] / 100.0 * zs[e] / 2.0 / mm[e] for e in zs) * 1000.0  # mmol per g PCB
        for fid in MEDIA:
            supply = comp[fid]["h2o2_mol_per_kg"] * 1000.0 / 1000.0  # mmol per g liquid
            out.append(
                {
                    "variant": v.key,
                    "medium": fid,
                    "flag": label,
                    "element": ",".join(zs),
                    "h2o2_demand_mmol_per_g_pcb": demand,
                    "h2o2_supply_mmol_per_g_liquid": supply,
                    "min_liquid_to_solid_g_per_g": demand / supply,
                    "status": (
                        NOT_EVALUATED + ": solid-to-liquid ratio not received (threshold given)"
                        if sl is None
                        else ("fires" if 1000.0 / sl < demand / supply else "clear")
                    ),
                }
            )
    return out


LOADINGS_G_PER_KG = (10.0, 50.0, 100.0)  # illustrative PCB loadings, g per kg liquid


def oxalate_flags(
    v: Variant, ref: dict, client: dict, comp: dict, oxid: dict, alpha_cl: dict
) -> list[dict]:
    """Oxalate sinks in the oxalic medium (the only medium containing oxalate)."""
    fid, t = "s01_oxa", MEDIA["s01_oxa"]
    med, wref = medium_id(fid), water_ref(t)
    mw = ref["molar_mass_water_kg_mol"]
    oa = ref["oxalic_acid"]
    pk1 = -ox.van_t_hoff_cp(
        -oa["pk1"]["value_298"], oa["pk1"]["dh_kj_mol"], oa["pk1"]["dcp_j_mol_k"], t
    )
    pk2 = -ox.van_t_hoff_cp(
        -oa["pk2"]["value_298"], oa["pk2"]["dh_kj_mol"], oa["pk2"]["dcp_j_mol_k"], t
    )
    mu_s, x_s = v.mu[(med, oa["constituent"])]
    a_h2ox_all = ox.activity_from_mu(
        mu_s, x_s, v.mu[(wref, oa["constituent"])][0], t, molal_reference=True, molar_mass_water=mw
    )
    ph = client["ph_operational"][fid]
    wf, mm = client["pcb_mass_fraction_percent"], ref["molar_masses_g_mol"]
    sl = client.get("solid_to_liquid_g_pcb_per_kg_liquid")
    out = []
    for dph in (0.0, -client["ph_uncertainty"], client["ph_uncertainty"]):
        a_ox, f0 = ox.free_oxalate_activity(a_h2ox_all, pk1, pk2, ph + dph)
        for name, sink in ref["oxalate_sinks"].items():
            state = sink["metal"]
            m = ref["metals"][state]
            el, n = m["element"], sink["n_metal"]
            dtr = v.transfer.get((m["anchor"], med))
            a_cl = alpha_cl.get((state, fid), 1.0)
            oxc = ref.get("oxalato_complexes", {}).get(state, {})
            a_oxc = 1.0 + sum(10.0 ** e["log_beta"] * a_ox ** int(k) for k, e in oxc.items())
            row = {
                "variant": v.key,
                "medium": fid,
                "flag": f"{name} precipitation",
                "element": el,
                "ph_used": ph + dph,
                "pk1_T": pk1,
                "pk2_T": pk2,
                "a_h2ox": a_h2ox_all * f0,
                "a_oxalate": a_ox,
                "log10_alpha_chloro": math.log10(a_cl),
                "log10_alpha_oxalato": math.log10(a_oxc),
                "source": sink["source"],
            }
            if dtr is None:
                row["status"] = NOT_EVALUATED + ": anchor transfer missing"
                out.append(row)
                continue
            to_kg_liquid = mw / comp[fid]["m_avg_kg_mol"]
            per_g = wf[el] / 100.0 / mm[el]  # mol metal per g PCB
            if sink["log_ksp"] is None:
                # log Ksp below which the dissolved metal would fall under 1 % of the board's
                # metal at each illustrative loading (central speciation).
                for load in LOADINGS_G_PER_KG:
                    c_target = 0.01 * per_g * load / to_kg_liquid  # molal-equivalent
                    free = c_target / (a_cl * a_oxc)
                    log_ksp_crit = (
                        n * math.log10(free) + n * dtr / (ox.rt(t) * ox.LN10) + math.log10(a_ox)
                    )
                    row[f"log_ksp_for_99pct_precip_at_{int(load)}g_per_kg"] = log_ksp_crit
                row["status"] = NOT_EVALUATED + ": no evaluated Ksp (threshold log Ksp given)"
                out.append(row)
                continue
            lk298, _ = ox.value_at(sink["log_ksp"], 298.15)
            lk = ox.van_t_hoff(lk298, sink["dh_kj_mol"], t)
            sol = {}
            for label, alpha, d in (
                ("central", a_cl * a_oxc, dtr),
                ("no_chloro", a_oxc, dtr),
                ("no_complexes", 1.0, dtr),
                ("no_medium_transfer", a_cl * a_oxc, 0.0),
            ):
                sol[label] = (
                    ox.oxalate_sink_solubility_molal(lk, n, d, a_ox, alpha, t) * to_kg_liquid
                )
                row[f"solubility_{label}_mol_per_kg_liquid"] = sol[label]
            row["log_ksp_T"] = lk
            row["ksp_t_corrected"] = sink["dh_kj_mol"] is not None
            for load in LOADINGS_G_PER_KG:
                avail = per_g * load
                row[f"max_dissolved_pct_at_{int(load)}g_per_kg"] = min(
                    100.0, 100.0 * sol["central"] / avail
                )
            thresh = sol["central"] / per_g
            row["loading_threshold_g_per_kg_liquid"] = thresh
            if sl is not None:
                row["status"] = "fires" if sl > thresh else "clear"
            elif thresh > 1000.0:
                row["status"] = "clear: threshold above 1 kg PCB per kg liquid"
            else:
                row["status"] = NOT_EVALUATED + ": S/L not received (threshold given)"
            out.append(row)
    return out


def spearman(a: list[float], b: list[float]) -> float | None:
    if len(a) < 3:
        return None

    def ranks(x):
        order = sorted(range(len(x)), key=lambda i: x[i])
        r = [0.0] * len(x)
        i = 0
        while i < len(x):
            j = i
            while j + 1 < len(x) and x[order[j + 1]] == x[order[i]]:
                j += 1
            for k in range(i, j + 1):
                r[order[k]] = (i + j) / 2.0
            i = j + 1
        return r

    ra, rb = ranks(a), ranks(b)
    try:
        return statistics.correlation(ra, rb)
    except statistics.StatisticsError:
        return None


def checks(
    summary: list[dict], oxid_all: list[dict], client: dict, flag_all: list[dict]
) -> list[dict]:
    out = []
    by = defaultdict(dict)
    for r in oxid_all:
        by[r["variant"]][r["medium"]] = r
    holds = [by[v]["s03_mal_gly_naoh"]["e_ox_v"] < by[v]["s02_mal"]["e_ox_v"] for v in by]
    gap = by["P"]["s02_mal"]["e_ox_v"] - by["P"]["s03_mal_gly_naoh"]["e_ox_v"]
    out.append(
        {
            "check": "(b) E_ox(malonic + glycine/NaOH) < E_ox(malonic)",
            "result": "holds in all variants" if all(holds) else "fails in some variant",
            "detail": f"difference {gap * 1000:.0f} mV (P); "
            "measured efficiencies drop for every metal",
        }
    )
    for med in MEDIA:
        rows = [r for r in summary if r["medium"] == med]
        if not rows:
            continue
        lowest = min(rows, key=lambda r: r["eta_P_v"])
        out.append(
            {
                "check": f"(c) Au has the smallest margin in {med}",
                "result": "yes"
                if lowest["element"] == "Au"
                else f"no ({lowest['element']} lowest)",
                "detail": f"lowest eta {lowest['eta_P_v']:.3f} V ({lowest['state_P']})",
            }
        )
        effs = [
            r
            for r in rows
            if r["efficiency_percent"] is not None and not r["intended_precipitation"]
        ]
        rho = spearman([r["eta_P_v"] for r in effs], [r["efficiency_percent"] for r in effs])
        out.append(
            {
                "check": f"(d) rank correlation eta vs efficiency, {med}",
                "result": NOT_EVALUATED + ": no efficiencies"
                if not effs
                else (f"rho = {rho:.2f}" if rho is not None else "undefined"),
                "detail": f"n = {len(effs)}, intended precipitation excluded; "
                "single runs, weak test",
            }
        )
    cu = next(
        r
        for r in flag_all
        if r["variant"] == "P"
        and r["flag"] == "CuC2O4 precipitation"
        and r["ph_used"] == client["ph_operational"]["s01_oxa"]
    )
    cu_result = (
        "Cu: fires"
        if cu["status"] == "fires"
        else "Cu: does not fire with chloro complexation "
        f"({cu['solubility_central_mol_per_kg_liquid']:.3g} mol/kg); "
        f"without it {cu['solubility_no_complexes_mol_per_kg_liquid']:.2g} mol/kg"
    )
    out.append(
        {
            "check": "(a) oxalate precipitation flag fires for Cu, Ni in oxalic medium",
            "result": cu_result,
            "detail": "precipitation confirmed experimentally (positive control); NiC2O4: no "
            "evaluated Ksp, threshold in m6_flags.csv",
        }
    )
    return out


def main() -> None:
    ref = yaml.safe_load(REFERENCE.read_text())
    client = yaml.safe_load(CLIENT.read_text())
    comp = compositions()
    oxid_all, margin_all, flag_all = [], [], []
    for vk in RUNS:
        v = Variant(vk)
        oxid = medium_oxidant(v, ref, client, comp)
        oxid_all += oxid
        mrows = margins(v, ref, {r["medium"]: r for r in oxid})
        margin_all += mrows
        flag_all += flags(v, ref, client, comp, {r["medium"]: r for r in oxid}, [r for r in mrows])
    best = best_state(margin_all)
    summary = element_summary(best, client)
    write_csv("m6_medium_oxidant.csv", oxid_all)
    write_csv("m6_margins.csv", margin_all)
    write_csv("m6_element_margins.csv", summary)
    write_csv("m6_medium_summary.csv", medium_summary(best, client, ref))
    write_csv("m6_flags.csv", flag_all)
    write_csv("m6_checks.csv", checks(summary, oxid_all, client, flag_all))


if __name__ == "__main__":
    main()
