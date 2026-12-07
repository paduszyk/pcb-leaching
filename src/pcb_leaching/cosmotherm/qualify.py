"""Qualification of published COSMO files from native evidence (spec 5.5.4-5.5.5).

``qualify`` reads a run's completed native COSMOtherm jobs (it never starts COSMOtherm),
applies the registry's benchmark tolerances and message rules and the user's qualification
policy, and writes the compatibility matrix:

* ``library/compatibility/compatibility.csv``: one row per (species, level, property mode);
* ``library/compatibility/compatibility.json``: the per-file summary read by
  ``library_readiness``. A file is ``validated`` only while its SHA-256 equals the hash
  recorded here, and the planner also requires the CTD hash to match.

Per (level, species) the order of checks is: level qualified (all required benchmarks pass)
-> probe completed for this exact file -> no error/unclassified messages for the species ->
every decision-requiring message covered by the policy. Property modes are then derived:
IDAC and activity only for neutral species, the native salt mode only for charged metal
species (a neutral complex's salt descriptor is its own transfer).
"""

from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass
from datetime import UTC, datetime
from importlib import resources
from pathlib import Path

import yaml
from pydantic import BaseModel, ConfigDict, ValidationError

from pcb_leaching.cosmotherm.extract import extract
from pcb_leaching.cosmotherm.planner import BACKEND
from pcb_leaching.cosmotherm.registry import CosmothermRegistry
from pcb_leaching.errors import DefinitionError
from pcb_leaching.execution.manifest import Manifest
from pcb_leaching.library.loader import Library
from pcb_leaching.provenance import sha256_bytes

COMPAT_DIR = "compatibility"
MODES = ("affinity", "transfer", "idac", "activity", "salt", "sigma_profile")
# expected_literature_radius: the cosmo_radius_differs_from_default note for a level whose metal
# radii come from definitions/metal_radii.yaml (BP_TZVP_MR, spec 5.5 amendment 2026-12-07).
# Accepted only when the element named in the message is a metal of that file; any other
# element keeps the file unverified.
TREATMENTS = {"relative_same_species", "not_used_at_level", "expected_literature_radius"}
_RADIUS_ELEMENT = re.compile(r"Radius for Element (\w+)")


def _literature_radius_element(message: str) -> bool:
    from pcb_leaching.turbomole.radii import load_metal_radii

    m = _RADIUS_ELEMENT.search(message)
    metals = {i.element.lower() for i in load_metal_radii().data.ions}
    return bool(m) and m.group(1).lower() in metals


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class LevelPolicy(_Strict):
    required_benchmarks: list[str]


class Policy(_Strict):
    schema_version: int
    decided: str
    levels: dict[str, LevelPolicy]
    message_rules: dict[str, dict[str, str]]


@dataclass(frozen=True)
class LoadedPolicy:
    data: Policy
    sha256: str


def load_policy(path: Path | None = None) -> LoadedPolicy:
    entry = path or resources.files("pcb_leaching.definitions").joinpath(
        "qualification_policy.yaml"
    )
    raw = entry.read_bytes()
    try:
        data = Policy.model_validate(yaml.safe_load(raw.decode("utf-8")))
    except (yaml.YAMLError, ValidationError) as exc:
        raise DefinitionError(f"Invalid qualification policy: {exc}") from exc
    for rule, per_level in data.message_rules.items():
        bad = set(per_level.values()) - TREATMENTS
        if bad:
            raise DefinitionError(f"policy rule {rule}: unknown treatment(s) {sorted(bad)}")
    return LoadedPolicy(data, sha256_bytes(raw))


def _read_csv(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def qualify(
    *,
    run_dir: Path,
    manifest: Manifest,
    lib: Library,
    run_name: str,
    registry: CosmothermRegistry,
    policy: LoadedPolicy,
    readiness: dict[str, dict[str, dict]],
    ctd: dict[str, str],
    ctd_sha256: dict[str, str],
    library_dir: Path,
) -> dict:
    extract(run_dir, manifest, lib, run_name, registry)
    out_dir = run_dir / "cosmo-rs" / "extracted"
    bench = _read_csv(out_dir / "benchmarks.csv")
    messages = _read_csv(out_dir / "native_messages.csv")
    jobs = {j.job_id: j for j in manifest.jobs(BACKEND)}

    level_ok: dict[str, str | None] = {}
    for level, lp in policy.data.levels.items():
        verdicts = {b["species_id"]: b["verdict"] for b in bench if b["level"] == level}
        bad = {
            s: verdicts.get(s, "missing")
            for s in lp.required_benchmarks
            if verdicts.get(s) != "pass"
        }
        level_ok[level] = None if not bad else f"level not qualified: benchmarks {bad}"

    # Which completed jobs used which exact file.
    used: dict[tuple[str, str, str], list[str]] = {}  # (level, sid, sha) -> [job ids]
    for j in jobs.values():
        if j.status != "completed":
            continue
        meta = json.loads((run_dir / j.workdir / "metadata.json").read_text("utf-8"))
        for f in meta["files"]:
            if f["origin"] == "project":
                used.setdefault((meta["level"], f["species_id"], f["sha256"]), []).append(j.job_id)

    now = datetime.now(UTC).isoformat(timespec="seconds")
    rows: list[dict] = []
    summary: dict[str, dict[str, dict]] = {}
    for level, entries in sorted(readiness.items()):
        for sid, e in sorted(entries.items()):
            sha = e.get("cosmo_sha256", "")
            ev = used.get((level, sid, sha), [])
            reasons: list[str] = []
            notes: list[str] = []
            scope = "full"
            status = "validated"
            if e["readiness"] in ("stale", "not_calculated", "invalid"):
                status, reasons = e["readiness"], [f"library entry is {e['readiness']}"]
            elif level not in policy.data.levels:
                status, reasons = "unverified", ["level not in qualification policy"]
            elif level_ok[level]:
                status, reasons = "unverified", [level_ok[level]]
            elif level not in ctd_sha256:
                status, reasons = "unverified", ["parameter file not found"]
            else:
                probe = jobs.get(f"{level}.probe.{sid}")
                if probe is None or probe.status != "completed":
                    status = "unverified"
                    reasons.append(f"probe {probe.status if probe else 'missing'}")
                elif probe.result.get("probe_sha256") not in (None, sha) or (
                    probe.job_id not in ev
                ):
                    status = "unverified"
                    reasons.append("probe ran on a different file")
                mine = [
                    m
                    for m in messages
                    if m["level"] == level
                    and (
                        m["compound"] == sid
                        or (m["job_id"] == f"{level}.probe.{sid}" and not m["compound"])
                    )
                ]
                for m in mine:
                    q, rule = m["qualification"], m["rule"]
                    if q == "harmless":
                        continue
                    if q == "error":
                        status = "invalid"
                        reasons.append(f"{rule}: {m['message']}")
                    elif q == "review":
                        if status == "validated":
                            status = "unverified"
                        reasons.append(f"unclassified message: {m['message']}")
                    else:  # decision_required
                        treat = policy.data.message_rules.get(rule, {}).get(level)
                        if treat is None:
                            if status == "validated":
                                status = "unverified"
                            reasons.append(f"{rule}: no policy decision for {level}")
                        elif treat == "expected_literature_radius" and not (
                            _literature_radius_element(m["message"])
                        ):
                            if status == "validated":
                                status = "unverified"
                            reasons.append(f"{rule}: not a literature-radius metal: {m['message']}")
                        elif treat == "relative_same_species":
                            scope = "relative_same_species"
                            notes.append(f"{rule} -> relative_same_species")
                        else:
                            notes.append(f"{rule} -> {treat}")
            # One message usually appears in every job that names the species; keep each
            # reason and note once, in first-seen order.
            reasons = list(dict.fromkeys(reasons))
            notes = list(dict.fromkeys(notes))
            charge = lib.species[sid].charge if sid in lib.species else None
            is_metal = bool(lib.species[sid].metal) if sid in lib.species else False
            kinds = {jid.split(".")[1] for jid in ev}
            modes = _modes(status, charge, is_metal, kinds)
            summary.setdefault(level, {})[sid] = {
                "status": status,
                "scope": scope if status == "validated" else None,
                "cosmo_sha256": sha,
                "ctd": ctd.get(level),
                "ctd_sha256": ctd_sha256.get(level),
                "candidate_id": e.get("candidate_id"),
                "modes": modes,
                "reasons": reasons,
                "notes": notes,
                "evidence_jobs": sorted(ev),
            }
            for mode, (mstatus, mreason) in modes.items():
                rows.append(
                    {
                        "species_id": sid,
                        "candidate_id": e.get("candidate_id"),
                        "level": level,
                        "protocol_id": level,
                        "ctd": ctd.get(level),
                        "ctd_sha256": ctd_sha256.get(level),
                        "cosmo_sha256": sha,
                        "property_mode": mode,
                        "status": mstatus,
                        "scope": scope if mstatus == "validated" else None,
                        "reason": "; ".join(dict.fromkeys(r for r in [*reasons, mreason] if r)),
                        "notes": "; ".join(notes),
                        "evidence_jobs": ";".join(sorted(ev)),
                        "run": run_name,
                        "policy_decided": policy.data.decided,
                        "timestamp": now,
                    }
                )
    cdir = library_dir / COMPAT_DIR
    cdir.mkdir(parents=True, exist_ok=True)
    _write_rows(cdir / "compatibility.csv", rows)
    doc = {
        "schema": 1,
        "generated": now,
        "run": run_name,
        "policy_sha256": policy.sha256,
        "policy_decided": policy.data.decided,
        "registry_sha256": registry.sha256,
        "levels": {
            lv: {"qualified": level_ok.get(lv) is None, "reason": level_ok.get(lv)}
            for lv in policy.data.levels
        },
        "entries": summary,
    }
    tmp = cdir / "compatibility.json.tmp"
    tmp.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(cdir / "compatibility.json")
    return doc


def _modes(status: str, charge: int | None, is_metal: bool, kinds: set[str]):
    out: dict[str, tuple[str, str]] = {}
    ok = status == "validated"

    def m(name: str, needs: str | None, supported: bool = True, why: str = ""):
        if not supported:
            out[name] = ("unsupported", why)
        elif not ok:
            out[name] = (status, "")
        elif needs is not None and needs not in kinds:
            out[name] = ("unverified", f"no completed {needs} job used this file")
        else:
            out[name] = ("validated", "")

    m("affinity", "affinity")
    m("transfer", "affinity")
    neutral = charge == 0
    m("idac", "gamma", neutral, "ions: IDAC reference is infinite dilution (1 by construction)")
    m("activity", "gamma", neutral, "single-ion activities are convention dependent")
    m(
        "salt",
        "salt",
        bool(is_metal and charge),
        "only charged metal species form salts; a neutral complex uses its transfer",
    )
    m("sigma_profile", "probe")
    return out


def _write_rows(path: Path, rows: list[dict]) -> None:
    cols = list(rows[0]) if rows else ["species_id"]
    tmp = path.with_suffix(".csv.tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r[k]) for k in cols})
    tmp.replace(path)


def overlay(readiness: dict[str, dict[str, dict]], library_dir: Path) -> dict:
    """Apply compatibility.json to library readiness: validated only for the same bytes."""
    p = library_dir / COMPAT_DIR / "compatibility.json"
    if not p.is_file():
        return readiness
    doc = json.loads(p.read_text("utf-8"))
    for level, entries in readiness.items():
        for sid, e in entries.items():
            q = doc.get("entries", {}).get(level, {}).get(sid)
            if not q or e["readiness"] in ("stale", "not_calculated"):
                continue
            if q["cosmo_sha256"] != e.get("cosmo_sha256"):
                continue  # a newer file; its qualification is pending
            if q["status"] == "validated":
                e["readiness"] = "validated"
            e["validated_scope"] = q.get("scope")
            e["qualified_ctd_sha256"] = q.get("ctd_sha256")
            e["qualification_status"] = q["status"]
    return readiness
