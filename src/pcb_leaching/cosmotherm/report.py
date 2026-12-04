"""Markdown run report from extracted COSMOtherm datasets (spec Section 13, minimal form).

The report is regenerated from the CSV files in ``cosmo-rs/extracted`` and the library
compatibility matrix; it never starts a native program. Values are shown per level and
species. Transfer values are listed only as same-species comparisons across media, never
ranked across species, and every row keeps its scope (diagnostic/production) and validity
scope (full / relative_same_species).
"""

from __future__ import annotations

import csv
import json
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path

from pcb_leaching.cosmotherm.planner import BACKEND
from pcb_leaching.execution.manifest import Manifest


def _csv(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _table(headers: list[str], rows: list[list]) -> list[str]:
    out = ["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    for r in rows:
        out.append("| " + " | ".join("" if v is None else str(v) for v in r) + " |")
    return out


def _f(x: str, nd: int = 3) -> str:
    try:
        return f"{float(x):.{nd}f}"
    except (TypeError, ValueError):
        return x or ""


def _validity(compat: dict | None) -> dict[tuple[str, str], str]:
    out: dict[tuple[str, str], str] = {}
    if compat is None:
        return out
    for lv, ents in compat["entries"].items():
        for sid, e in ents.items():
            out[(lv, sid)] = (
                f"validated ({e['scope']})" if e["status"] == "validated" else e["status"]
            )
    return out


def _composition_line(transfer_rows: list[dict]) -> str:
    """Composition status of the media actually used, from the extracted rows."""
    by: dict[str, set[str]] = {}
    for r in transfer_rows:
        by.setdefault(r.get("medium_status") or "unknown", set()).add(r["medium_id"])
    if not by:
        return "* Compositions: no formulation media in this run."
    parts = [f"{st}: {', '.join(sorted(m))}" for st, m in sorted(by.items())]
    return (
        "* Composition status of the media (100 g total-mass basis; S03 acid/base scenarios "
        "are hypotheses, hence provisional): " + "; ".join(parts) + "."
    )


def _levels_line(compat: dict | None) -> str:
    """Which calculation levels the results may be read at (qualification state)."""
    if compat is None:
        return "* Calculation levels: no compatibility matrix; every level unverified"
    ok = sorted(lv for lv, v in compat["levels"].items() if v["qualified"])
    bad = sorted(
        f"{lv} unqualified ({v['reason']})"
        for lv, v in compat["levels"].items()
        if not v["qualified"]
    )
    return f"* Calculation levels: **{' and '.join(ok) or 'none'} only**" + (
        f"; {'; '.join(bad)}" if bad else ""
    )


def _reaction_section(rows: list[dict]) -> list[str]:
    """Exchange-reaction solvation contributions, if 'cosmo-rs reactions' has been run."""
    if not rows:
        return []
    done = [r for r in rows if r["status"] == "computed"]
    L = [
        "",
        "## Exchange reactions: solvation contributions (opt-in, scope same_metal_reaction)",
        "",
        "ΔΔ_r,solv = Σ ν_i [Mu_i(medium) − Mu_i(pure water)], pseudo-chemical potentials at "
        "each medium's composition, kJ/mol; negative values shift the exchange toward the "
        "product relative to water. Not a reaction Gibbs energy or equilibrium constant. Valid "
        "within one metal only.",
        "",
    ]
    for col, title in (
        ("delta_r_solv_kj_mol", "ΔΔ_r,solv (medium vs pure water)"),
        (
            "delta_r_solv_plus_ligands_kj_mol",
            "ΔΔ_r,solv + RT Σ ν ln x (free Cl⁻ and water at their mole fractions); compare "
            "only between media at the same temperature",
        ),
    ):
        media = sorted({r["medium_id"] for r in done if r.get(col)})
        by: dict[tuple, dict[str, str]] = {}
        for r in done:
            key = (r["level"], r["reaction_id"], r["product_charge"], r["validity_scope"])
            by.setdefault(key, {})[r["medium_id"]] = r.get(col)
        L += [f"**{title}**", ""]
        L += _table(
            ["Level", "Reaction", "Product charge", "Validity", *media],
            [[*k, *[_f(v.get(m), 2) for m in media]] for k, v in sorted(by.items())],
        )
        L += [""]
    missing = sorted({(r["reaction_id"], r["status"]) for r in rows if r["status"] != "computed"})
    if missing:
        L += ["Not computable:", ""] + [f"* {rid}: {st}" for rid, st in missing]
    return L


def write_report(
    run_dir: Path, manifest: Manifest, run_name: str, purpose: str, library_dir: Path
) -> Path:
    ex = run_dir / "cosmo-rs" / "extracted"
    rep = json.loads((ex / "extraction_report.json").read_text("utf-8"))
    compat_path = library_dir / "compatibility" / "compatibility.json"
    compat = json.loads(compat_path.read_text("utf-8")) if compat_path.is_file() else None
    jobs = manifest.jobs(BACKEND)
    program = next((j.result.get("program") for j in jobs if j.result.get("program")), None)
    ctds = sorted(
        {(j.levels[0], j.result.get("ctd_read")) for j in jobs if j.result.get("ctd_read")}
    )
    L: list[str] = [
        f"# COSMOtherm run report: {run_name}",
        "",
        f"Generated {datetime.now(UTC).isoformat(timespec='seconds')} from extracted datasets; "
        "no native program was started for this report.",
        "",
        f"* Purpose: **{purpose}**. "
        + (
            "All results are diagnostic and must not enter production rankings."
            if purpose != "production"
            else ""
        ),
        f"* COSMOtherm {program.get('version')}, build {program.get('build')}"
        if program
        else "* COSMOtherm: not recorded",
        "* Parameter files read: " + ", ".join(f"{lv}: {c}" for lv, c in ctds),
        _levels_line(compat),
        f"* Scope of rows: {', '.join(rep.get('scope', []))}",
        "",
        "## Jobs",
        "",
    ]
    cnt = Counter((j.levels[0], j.kind, j.status) for j in jobs)
    L += _table(
        ["Level", "Kind", "Status", "Jobs"],
        [[lv, k, s, n] for (lv, k, s), n in sorted(cnt.items())],
    )
    L += ["", "## Compatibility (spec 5.5.5)", ""]
    if compat is None:
        L.append("No compatibility matrix yet (`pcb-leaching library qualify RUN`).")
    else:
        L.append(f"Policy decided {compat['policy_decided']}; generated {compat['generated']}.")
        L.append("")
        L += _table(
            ["Level", "Qualified", "Reason"],
            [[lv, v["qualified"], v["reason"] or ""] for lv, v in sorted(compat["levels"].items())],
        )
        L.append("")
        rows = []
        for lv, ents in sorted(compat["entries"].items()):
            for sid, e in sorted(ents.items()):
                rows.append(
                    [
                        lv,
                        sid,
                        e["status"],
                        e["scope"] or "",
                        ", ".join(k for k, v in e["modes"].items() if v[0] == "validated"),
                        "; ".join(e["reasons"])[:160],
                    ]
                )
        L += _table(["Level", "Species", "Status", "Scope", "Validated modes", "Reason"], rows)
    L += ["", "## Comparisons with COSMObase", ""]
    L += [
        "Protocol-equivalence benchmarks need the same geometry in both files and get a "
        "pass/fail verdict. Pairs with different geometries are scientific sensitivity "
        "comparisons (spec 5.5.4) and get none.",
        "",
    ]
    L += _table(
        [
            "Level",
            "Species",
            "Geometry Δ Å",
            "ΔMu kJ/mol",
            "Area rel.",
            "Volume rel.",
            "σ L1/area",
            "Verdict",
        ],
        [
            [
                b["level"],
                b["species_id"],
                _f(b.get("geometry_max_dev_a"), 4),
                _f(b["delta_kj_mol"], 5),
                _f(b.get("area_rel_diff"), 4),
                _f(b.get("volume_rel_diff"), 4),
                _f(b.get("sigma_profile_l1_rel_area"), 4),
                b.get("verdict"),
            ]
            for b in _csv(ex / "benchmarks.csv")
        ],
    )
    L += [
        "",
        "## Transfer from water (same species, same level and temperature)",
        "",
        "Δ = Mu(medium) − Mu(pure water), pseudo-chemical potentials, kJ/mol. Values of "
        "different species are not comparable with each other; single-ion values are "
        "convention dependent.",
        "",
    ]
    validity = _validity(compat)
    tr = [
        r
        for r in _csv(ex / "transfer_gibbs_energies.csv")
        if not r.get("note") or "single-ion" in r.get("note", "")
    ]
    media = sorted({r["medium_id"] for r in tr})
    by: dict[tuple[str, str], dict[str, str]] = {}
    for r in tr:
        by.setdefault((r["level"], r["species_id"]), {})[r["medium_id"]] = r["delta_tr_mu_kj_mol"]
    L += _table(
        ["Level", "Species", "Validity", *media],
        [
            [lv, sid, validity.get((lv, sid), "unknown"), *[_f(v.get(m), 2) for m in media]]
            for (lv, sid), v in sorted(by.items())
        ],
    )
    L += [
        "",
        "## Salt descriptors: transfer from water (native salt screening, ΔG_fus = 0)",
        "",
        "Per formula unit (one metal atom); shared solvent ions enter at their finite-x "
        "pseudo-chemical potential.",
        "",
    ]
    st = _csv(ex / "salt_transfer_gibbs_energies.csv")
    smedia = sorted({r["medium_id"] for r in st})
    sby: dict[tuple[str, str], dict[str, str]] = {}
    for r in st:
        sby.setdefault((r["level"], r["salt_id"]), {})[r["medium_id"]] = r[
            "delta_tr_mu_salt_kj_mol"
        ]
    L += _table(
        ["Level", "Salt", *smedia],
        [[lv, s, *[_f(v.get(m), 2) for m in smedia]] for (lv, s), v in sorted(sby.items())],
    )
    L += [
        "",
        "## Solvent rankings across species forms of one metal (spec 13.2)",
        "",
        "Media ranked by transfer from water (lower = more favourable), per level, descriptor "
        "and temperature; forms of one metal compared on their common media. *Robust* means "
        "the solvent order does not depend on the assumed species form; it does not establish "
        "the dissolved speciation. A *not robust* metal has no metal-level solvent ranking.",
        "",
    ]
    rv = _csv(ex / "ranking_verdicts.csv")
    if rv:
        L.append(f"Policy: {rv[0]['policy']}.")
        L.append("")
    L += _table(
        [
            "Level",
            "Descriptor",
            "T / K",
            "Metal",
            "Forms",
            "Media",
            "min ρ",
            "min τ_b",
            "Same best",
            "Verdict",
            "Notes",
        ],
        [
            [
                v["level"],
                v["descriptor"],
                v["temperature_k"],
                v["metal"],
                v["forms"],
                v["media"],
                _f(v["min_spearman_rho"], 2),
                _f(v["min_kendall_tau_b"], 2),
                v["same_best_medium"],
                f"**{v['verdict']}**",
                ", ".join(
                    n
                    for n, on in (
                        ("small sample", v.get("small_sample") == "True"),
                        ("provisional media", v["provisional_media"] == "True"),
                        ("diagnostic", v["scope"] == "diagnostic"),
                    )
                    if on
                ),
            ]
            for v in rv
        ],
    )
    L += ["", "## Water and H₂O₂ effects (matched compositions)", ""]
    ce = _csv(ex / "composition_effects.csv")
    L += _table(
        ["Level", "Formulation", "Species", "Effect", "Δ kJ/mol", "Solute state"],
        [
            [
                r["level"],
                r["formulation_id"],
                r["species_id"],
                r["effect"],
                _f(r["delta_mu_kj_mol"], 2),
                r["solute_state"],
            ]
            for r in ce
        ],
    )
    L += _reaction_section(_csv(ex / "reaction_solvation.csv"))
    L += ["", "## Native messages by level", ""]
    msg_rows = []
    for lv, rules in rep.get("messages", {}).items():
        for rule, v in rules.items():
            msg_rows.append(
                [lv, rule, v["qualification"], v["jobs"], ", ".join(v["compounds"])[:120]]
            )
    L += _table(["Level", "Rule", "Reading", "Jobs", "Compounds"], msg_rows)
    L += ["", "## Coverage", ""]
    L += [
        f"* {k}: {v}"
        for k, v in rep.items()
        if k
        in (
            "chemical_potentials",
            "activity_coefficients",
            "salt_affinities",
            "sigma_profiles",
            "sigma_potentials",
            "failures",
        )
    ]
    L += [
        f"* .out/.tab cross-check: {rep['tab_crosscheck']}",
        f"* Salt reconstruction check: {rep.get('salt_reconstruction')}",
        "",
        "## Limitations",
        "",
        "* Infinite-dilution affinity descriptors, not equilibrium speciation or leaching "
        "yields (spec 1.1).",
        "* Metal species validated at most for same-species comparisons across media; "
        "COSMOtherm marks their element parameters as low quality.",
        _composition_line(_csv(ex / "transfer_gibbs_energies.csv")),
        "",
    ]
    out = run_dir / "reports" / "summary.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(L), encoding="utf-8")
    return out
