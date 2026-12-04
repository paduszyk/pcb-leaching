"""Extract native COSMOtherm results into CSV datasets (spec Sections 9 and 11).

Re-extraction never starts COSMOtherm and is idempotent. Chemical potentials come from the
.out file (manual Example 4-2) and are cross-checked against the ``ctab`` table of the .tab
file when a table with ``Compound`` and ``Mu`` columns is found. Derived quantities use only
pairs with the same species, level and temperature:

* ``transfer_gibbs_energies.csv``: Mu(medium) - Mu(pure water reference) (spec 9.4);
* ``composition_effects.csv``: Mu(B) - Mu(A) (water) and Mu(C) - Mu(B) (peroxide) (spec 9.5);
* ``benchmarks.csv``: Mu(project file) - Mu(COSMObase file) in water (spec 5.5.4).

Every row carries ``scope``: ``diagnostic`` for qualification runs or unverified files, which
must never enter production rankings. Salt, activity-coefficient, sigma-profile and
sigma-potential tables are listed as pending until a native .tab/.prf/.pot fixture has fixed
their layout; their native files stay in the attempt directories.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

from pcb_leaching.cosmotherm.planner import BACKEND
from pcb_leaching.cosmotherm.tabfile import parse_tab
from pcb_leaching.execution.manifest import Manifest
from pcb_leaching.library.loader import Library

MU_PROPERTY = "Chemical potential of the compound in the mixture"
REFERENCE_STATE = "pseudo-chemical potential (mu - RT ln x), mole-fraction scale"
OUT_HALF_ULP = 0.5e-5  # .out prints five decimals (manual Example 4-2)
PENDING = {
    "gamma": "activity-coefficient table layout not yet confirmed by a native .tab fixture",
    "salt": "salt-solubility table layout not yet confirmed by a native .tab fixture",
    "sigma_profile": ".prf layout not yet confirmed by a native fixture",
    "sigma_potential": ".pot layout not yet confirmed by a native fixture",
}


def _half_ulp(text: str) -> float:
    """Half a unit in the last printed decimal of a table cell (exponent forms included)."""
    core = text.strip("[]")
    mant, _, exp = core.upper().replace("D", "E").partition("E")
    decimals = len(mant.split(".", 1)[1]) if "." in mant else 0
    return 0.5 * 10 ** (-decimals) * 10 ** (int(exp) if exp else 0)


def _tab_mu(tab_path: Path) -> tuple[dict[str, tuple[float, float]] | None, str]:
    if not tab_path.is_file():
        return None, "no .tab file"
    tab = parse_tab(tab_path)
    hits = [b for b in tab.blocks if "Compound" in b.header and "Mu" in b.header]
    if len(hits) != 1:
        return None, f"{len(hits)} table(s) with Compound and Mu columns"
    b = hits[0]
    ci, mi = b.column("Compound"), b.column("Mu")
    out: dict[str, tuple[float, float]] = {}
    for row in b.rows:
        if row[mi].value is None:
            return None, f"non-numeric Mu for {row[ci].text}"
        out[row[ci].text] = (row[mi].value, _half_ulp(row[mi].text))
    return out, "ok"


def _write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".csv.tmp")
    cols: list[str] = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in cols})
    tmp.replace(path)


def extract(run_dir: Path, manifest: Manifest, lib: Library, run_name: str) -> dict:
    jobs = manifest.jobs(BACKEND)
    mu_rows: list[dict] = []
    failures: list[dict] = []
    pending: dict[str, list[str]] = {}
    for j in jobs:
        if j.status != "completed":
            failures.append(
                {"job_id": j.job_id, "kind": j.kind, "status": j.status, "reason": j.reason}
            )
            continue
        meta = json.loads((run_dir / j.workdir / "metadata.json").read_text("utf-8"))
        if j.kind in ("gamma", "salt"):
            pending.setdefault(j.kind, []).append(j.job_id)
        if meta["expect"].get("sigma_profile"):
            pending.setdefault("sigma_profile", []).append(j.job_id)
        if meta["expect"].get("sigma_potential"):
            pending.setdefault("sigma_potential", []).append(j.job_id)
        mus = j.result.get("mu_kj_mol")
        if not mus:
            continue
        adir = run_dir / j.result["attempt_dir"]
        tab_mu, tab_note = _tab_mu(adir / "job.tab")
        medium = meta.get("medium") or {}
        files = {f["compound"]: f for f in meta["files"]}
        unverified = any(f["readiness_at_plan"] != "validated" for f in meta["files"])
        scope = "diagnostic" if meta["purpose"] != "production" or unverified else "production"
        fractions = medium.get("mole_fractions") or {"wat": 1.0}
        for idx, mix in enumerate(mus):
            temp = meta["expect"]["mixtures"][idx]["T_K"]
            for comp, value in mix.items():
                f = files[comp]
                sid = f["species_id"]
                if tab_mu is None:
                    check = f"not checked: {tab_note}"
                elif comp not in tab_mu:
                    check = "compound missing in .tab"
                elif abs(tab_mu[comp][0] - value) <= tab_mu[comp][1] + OUT_HALF_ULP + 1e-12:
                    check = "agree"
                else:
                    check = f"DISAGREE (.tab {tab_mu[comp][0]})"
                x = fractions.get(comp, 0.0) if f["origin"] == "project" else 0.0
                mu_rows.append(
                    {
                        "run_id": run_name,
                        "job_id": j.job_id,
                        "job_kind": j.kind,
                        "attempt_dir": j.result["attempt_dir"],
                        "scope": scope,
                        "level": meta["level"],
                        "medium_id": medium.get("id", "probe_water@298.15K"),
                        "medium_status": medium.get("status", "reported"),
                        "formulation_id": medium.get("formulation_id"),
                        "variant": medium.get("variant"),
                        "temperature_k": temp,
                        "compound": comp,
                        "species_id": sid,
                        "file_origin": f["origin"],
                        "charge": lib.species[sid].charge if sid in lib.species else None,
                        "mole_fraction": x,
                        "concentration": "infinite_dilution" if x == 0 else "finite",
                        "native_property": MU_PROPERTY,
                        "native_value": value,
                        "native_unit": "kJ/mol",
                        "property": "mu_pseudo",
                        "value": value,
                        "unit": "kJ/mol",
                        "reference_state": REFERENCE_STATE,
                        "readiness_at_plan": f["readiness_at_plan"],
                        "tab_crosscheck": check,
                        "warnings": len(j.result.get("warnings", [])),
                    }
                )
    out_dir = run_dir / "cosmo-rs" / "extracted"
    _write(out_dir / "chemical_potentials.csv", mu_rows)
    transfer, effects, bench = _derived(mu_rows)
    _write(out_dir / "transfer_gibbs_energies.csv", transfer)
    _write(out_dir / "composition_effects.csv", effects)
    _write(out_dir / "benchmarks.csv", bench)
    _write(out_dir / "failures.csv", failures)
    disagree = [r for r in mu_rows if r["tab_crosscheck"].startswith("DISAGREE")]
    report = {
        "chemical_potentials": len(mu_rows),
        "transfer": len(transfer),
        "composition_effects": len(effects),
        "benchmarks": len(bench),
        "failures": len(failures),
        "tab_crosscheck": {
            "agree": sum(r["tab_crosscheck"] == "agree" for r in mu_rows),
            "disagree": len(disagree),
            "not_checked": sum(r["tab_crosscheck"].startswith("not checked") for r in mu_rows),
        },
        "pending_adapters": {k: {"jobs": v, "why": PENDING[k]} for k, v in pending.items()},
        "scope": sorted({r["scope"] for r in mu_rows}),
    }
    (out_dir / "extraction_report.json").write_text(json.dumps(report, indent=1) + "\n", "utf-8")
    return report


def _derived(rows: list[dict]) -> tuple[list[dict], list[dict], list[dict]]:
    affinity = [r for r in rows if r["job_kind"] == "affinity" and r["file_origin"] == "project"]
    key = {(r["level"], r["medium_id"], r["species_id"]): r for r in affinity}
    refs = {
        (r["level"], r["temperature_k"], r["species_id"]): r
        for r in affinity
        if r["medium_id"].startswith("ref_water@")
    }
    transfer: list[dict] = []
    effects: list[dict] = []
    for r in affinity:
        if r["medium_id"].startswith("ref_water@"):
            continue
        ref = refs.get((r["level"], r["temperature_k"], r["species_id"]))
        if ref is None:
            continue
        both_dilute = r["concentration"] == ref["concentration"] == "infinite_dilution"
        transfer.append(
            {
                "level": r["level"],
                "species_id": r["species_id"],
                "charge": r["charge"],
                "medium_id": r["medium_id"],
                "medium_status": r["medium_status"],
                "reference_medium_id": ref["medium_id"],
                "temperature_k": r["temperature_k"],
                "delta_tr_mu_kj_mol": r["value"] - ref["value"],
                "convention": REFERENCE_STATE,
                "note": None
                if both_dilute and r["charge"] == 0
                else (
                    "single-ion value; convention dependent"
                    if both_dilute
                    else "species is a solvent constituent at finite x; not an infinite-"
                    "dilution transfer"
                ),
                "scope": "diagnostic" if "diagnostic" in (r["scope"], ref["scope"]) else r["scope"],
                "source_jobs": f"{r['job_id']};{ref['job_id']}",
            }
        )
    for (level, medium, sid), c in key.items():
        if not medium.endswith(".reported"):
            continue
        fid = medium[: -len(".reported")]
        a = key.get((level, f"{fid}.A_dry", sid))
        b = key.get((level, f"{fid}.B_water", sid))
        for name, hi, lo in (("water_effect", b, a), ("peroxide_effect", c, b)):
            if hi is None or lo is None:
                continue
            effects.append(
                {
                    "level": level,
                    "formulation_id": fid,
                    "species_id": sid,
                    "effect": name,
                    "from_medium": lo["medium_id"],
                    "to_medium": hi["medium_id"],
                    "temperature_k": hi["temperature_k"],
                    "delta_mu_kj_mol": hi["value"] - lo["value"],
                    "solute_state": "infinite_dilution"
                    if hi["concentration"] == lo["concentration"] == "infinite_dilution"
                    else "finite in at least one medium",
                    "scope": "diagnostic"
                    if "diagnostic" in (hi["scope"], lo["scope"])
                    else hi["scope"],
                }
            )
    bench: list[dict] = []
    bjobs: dict[str, dict[str, dict]] = {}
    for r in rows:
        if r["job_kind"] == "benchmark":
            bjobs.setdefault(r["job_id"], {})[r["compound"]] = r
    for jid, comps in sorted(bjobs.items()):
        refs_ = [c for c in comps if c.startswith("ref_")]
        for rc in refs_:
            sid = rc[len("ref_") :]
            if sid not in comps:
                continue
            p, q = comps[sid], comps[rc]
            bench.append(
                {
                    "job_id": jid,
                    "level": p["level"],
                    "species_id": sid,
                    "temperature_k": p["temperature_k"],
                    "mu_project_kj_mol": p["value"],
                    "mu_cosmobase_kj_mol": q["value"],
                    "delta_kj_mol": p["value"] - q["value"],
                    "comparison": "different geometries possible; tolerance not yet set",
                }
            )
    return transfer, effects, bench
