"""Plan native COSMOtherm jobs for a run (spec Sections 5.5.4, 7.2 and 8).

Job kinds, all per calculation level:

``probe``      one generated species at infinite dilution in project water (298.15 K), with
               ``sprf``: the per-species native probe of spec 5.5.4 plus its sigma profile.
``benchmark``  a project file and the licensed COSMObase file of the same species, both
               infinitely dilute in project water (298.15 K), with ``sprf``: protocol
               comparison against a trusted reference (spec 5.5.4).
``affinity``   one medium (solvent composition or reference) with every selected solute at
               infinite dilution; ``ctab`` (and ``spot`` when sigma potentials are requested).
``gamma``      activity coefficients in one medium (finite components and infinitely dilute
               neutral solutes).
``salt``       native salt solubility screening of the electroneutral salt definitions in one
               medium (DGfus = 0).

The compatibility gate (spec 5.5.5) is applied here and again immediately before execution:
in a ``production`` run every COSMO file must be ``validated``; in a ``qualification`` run
``unverified`` files are allowed and every result is diagnostic. ``invalid``, ``stale``,
``withdrawn`` or missing files are never used. Species whose probe failed for the same file
hash are left out of downstream jobs with a recorded reason.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

from pcb_leaching.compositions.resolver import CompositionResolver
from pcb_leaching.compositions.variants import Medium, matched_variants, water_reference
from pcb_leaching.config import SENSITIVITY_LEVELS, RunConfig
from pcb_leaching.cosmotherm.inputs import (
    CompoundLine,
    InputDeck,
    gamma_line,
    salt_solubility,
    simple_mixture,
)
from pcb_leaching.cosmotherm.registry import CosmothermRegistry
from pcb_leaching.errors import CompositionError, ConfigError
from pcb_leaching.library.loader import Library
from pcb_leaching.provenance import sha256_bytes, sha256_file

BACKEND = "cosmotherm"
PROBE_TEMPERATURE_K = 298.15
PROBE_SOLVENT = "wat"
ALLOWED_READINESS = {
    "production": {"validated"},
    "qualification": {"validated", "unverified"},
}
# Levels whose TURBOMOLE protocol is blocked (Milestone 1, calculation-protocols.md).
BLOCKED_LEVELS = {"BP_SVP_AM1": "TURBOMOLE-only AM1 step forces a singlet (Milestone 1 finding)"}


@dataclass(frozen=True)
class CosmoFile:
    species_id: str
    level: str
    path: Path
    sha256: str
    readiness: str
    origin: str  # "project" | "cosmobase"
    scope: str | None = None  # validated_scope: "full" | "relative_same_species"
    qualified_ctd_sha256: str | None = None
    # A conformer set (Milestone 5): path is the first conformer, sha256 the set's digest.
    conformers: tuple[Path, ...] = ()


@dataclass(frozen=True)
class Software:
    executable: Path
    executable_sha256: str
    parameter_directory: Path
    license_directory: Path
    cosmobase_directory: Path | None
    ctd: dict[str, str]  # level -> CTD file name
    ctd_sha256: dict[str, str]  # level -> sha256 (missing when the file is absent)


@dataclass
class PlannedNativeJob:
    job_id: str
    kind: str
    level: str
    species_id: str | None
    medium: Medium | None
    status: str  # ready | blocked
    reason: str
    deck: InputDeck | None
    files: list[CosmoFile]
    expect: dict
    fingerprint: str = ""
    inp_text: str = ""
    depends_on: list[str] = field(default_factory=list)


@dataclass
class NativePlan:
    run: str
    purpose: str
    levels: list[str]
    jobs: list[PlannedNativeJob] = field(default_factory=list)
    media: list[Medium] = field(default_factory=list)
    excluded: dict[str, dict[str, str]] = field(default_factory=dict)  # level -> species -> why

    def summary(self) -> dict:
        by_kind: dict[str, dict[str, int]] = {}
        for j in self.jobs:
            by_kind.setdefault(j.kind, {}).setdefault(j.status, 0)
            by_kind[j.kind][j.status] += 1
        return {
            "run": self.run,
            "purpose": self.purpose,
            "levels": self.levels,
            "media": [
                {"id": m.medium_id, "status": m.status, "T_K": m.temperature_k} for m in self.media
            ],
            "jobs": by_kind,
            "native_jobs": sum(1 for j in self.jobs if j.status == "ready"),
            "blocked_jobs": sum(1 for j in self.jobs if j.status == "blocked"),
            "excluded_species": self.excluded,
        }


# --- media -------------------------------------------------------------------------------------


def plan_media(run_cfg: RunConfig, resolver: CompositionResolver) -> list[Medium]:
    sel = run_cfg.solvents
    formulations = sel.formulations or sorted(resolver.catalog.formulations)
    media: list[Medium] = []
    temps: set[float] = set()
    for fid in formulations:
        if fid not in resolver.catalog.formulations:
            raise CompositionError(f"unknown formulation {fid!r} in run configuration")
        scenario = sel.scenarios.get(fid)
        res = resolver.resolve(fid, scenario=scenario)
        status = res.status
        reason = res.blocked_reason
        if status == "provisional" and not run_cfg.allow_provisional_compositions:
            status, reason = "blocked", "provisional composition; allow_provisional_compositions"
        media.append(
            Medium(
                f"{fid}.reported",
                res.temperature_k,
                dict(sorted(res.mole_fractions.items())),
                status,
                "formulation",
                fid,
                None,
                res.scenario,
                reason,
                tuple(res.assumptions),
            )
        )
        temps.add(res.temperature_k)
        if sel.include_generated_variants:
            study = run_cfg.composition_study
            wanted = {
                "A_dry": study.dry,
                "B_water": study.hydrated,
                "C_water_h2o2": study.hydrogen_peroxide,
            }
            for key, m in matched_variants(resolver, fid, scenario=scenario).items():
                if not wanted[key]:
                    continue
                if key == "C_water_h2o2":
                    continue  # identical to the reported composition; not run twice
                if m.status == "provisional" and not run_cfg.allow_provisional_compositions:
                    m = Medium(
                        m.medium_id,
                        m.temperature_k,
                        {},
                        "blocked",
                        m.kind,
                        m.formulation_id,
                        m.variant,
                        m.scenario,
                        "provisional composition",
                        m.assumptions,
                    )
                media.append(m)
    if "water" in run_cfg.references:
        for t in sorted(temps):
            media.append(water_reference(t))
    return media


def medium_components(
    run_cfg: RunConfig, resolver: CompositionResolver
) -> tuple[dict[str, list[str]], list[str]]:
    """Constituents every selected medium needs, independent of the provisional-basis gate.

    Returns ``(species_id -> medium IDs, unresolved notes)``. A provisional composition still
    names its constituents, so they are listed even when ``allow_provisional_compositions`` is
    false; a formulation without a selected scenario cannot be resolved and is reported as a
    note. The TURBOMOLE plan uses this to warn when a medium constituent is not in the run's
    species selection (spec 5.5.5: missing mandatory solvent components block production).
    """
    sel = run_cfg.solvents
    needed: dict[str, set[str]] = {}
    notes: list[str] = []

    def take(medium_id: str, fractions: dict[str, float]) -> None:
        for sid, x in fractions.items():
            if x > 0:
                needed.setdefault(sid, set()).add(medium_id)

    temps: set[float] = set()
    for fid in sel.formulations or sorted(resolver.catalog.formulations):
        scenario = sel.scenarios.get(fid)
        res = resolver.resolve(fid, scenario=scenario)
        temps.add(res.temperature_k)
        if not res.mole_fractions:
            notes.append(f"{fid}: {res.blocked_reason or 'not resolved'}")
            continue
        take(f"{fid}.reported", res.mole_fractions)
        if sel.include_generated_variants:
            for m in matched_variants(resolver, fid, scenario=scenario).values():
                if m.mole_fractions:
                    take(m.medium_id, m.mole_fractions)
    if "water" in run_cfg.references:
        for t in sorted(temps):
            ref = water_reference(t)
            take(ref.medium_id, ref.mole_fractions)
    return {s: sorted(v) for s, v in sorted(needed.items())}, notes


# --- files and gate ------------------------------------------------------------------------------


def project_files(readiness: dict[str, dict[str, dict]], library_dir: Path) -> dict:
    out: dict[str, dict[str, CosmoFile]] = {}
    for level, entries in readiness.items():
        for sid, e in entries.items():
            if e.get("ensemble"):  # a published conformer set (Milestone 5)
                path = library_dir / e["cosmo_file"]
                conformers = tuple(library_dir / p for p in e.get("conformers", []))
            else:
                path = library_dir / "cosmo" / level / e["cosmo_file"]
                conformers = ()
            out.setdefault(level, {})[sid] = CosmoFile(
                sid,
                level,
                path,
                e.get("cosmo_sha256", ""),
                e["readiness"],
                "project",
                e.get("validated_scope"),
                e.get("qualified_ctd_sha256"),
                conformers,
            )
    return out


def conformer_set_sha256(paths) -> str:
    """Digest of a conformer set: file names and contents, in block order (one file: its
    own hash). Shared with the published ensembles of pcb_leaching.library.conformers."""
    from pcb_leaching.library.conformers import ensemble_sha256

    return ensemble_sha256(paths)


def _conformer_number(p: Path, sid: str) -> int | None:
    tail = p.stem[len(sid) + 2 :] if p.stem.startswith(f"{sid}_c") else ""
    return int(tail) if tail.isdigit() else None


def apply_conformer_sets(files: dict, run_cfg: RunConfig, project_root: Path) -> dict:
    """Replace library files by the conformer sets that ``run_cfg.conformer_sets`` names."""
    if not run_cfg.conformer_sets:
        return files
    if run_cfg.purpose != "qualification":
        raise ConfigError(
            "conformer_sets are allowed only in a qualification run: the conformer files are "
            "not qualified, so their results must stay diagnostic"
        )
    if len(run_cfg.levels) != 1:
        raise ConfigError("conformer_sets need a single-level run (the files are per level)")
    (level,) = run_cfg.levels
    out = {lv: dict(v) for lv, v in files.items()}
    for sid, d in sorted(run_cfg.conformer_sets.items()):
        base = Path(d) if Path(d).is_absolute() else project_root / d
        found = [
            (n, p)
            for p in base.glob(f"{sid}_c*.cosmo")
            if (n := _conformer_number(p, sid)) is not None
        ]
        paths = tuple(p for _, p in sorted(found))
        if not paths:
            raise ConfigError(f"conformer set for {sid!r}: no {sid}_c<k>.cosmo in {base}")
        if len(paths) == 1:  # one conformer: a replacement structure, not a conformer block
            out.setdefault(level, {})[sid] = CosmoFile(
                sid, level, paths[0], sha256_file(paths[0]), "unverified", "project"
            )
            continue
        out.setdefault(level, {})[sid] = CosmoFile(
            sid, level, paths[0], conformer_set_sha256(paths), "unverified", "project", None,
            None, paths,
        )
    return out


def find_cosmobase(directory: Path | None, level_dir: str, name: str) -> Path | None:
    if directory is None:
        return None
    base = directory / level_dir
    for d in (base, base / name[:1]):
        for ext in (".cosmo", ".ccf"):
            p = d / f"{name}{ext}"
            if p.is_file():
                return p
    return None


def _gate(f: CosmoFile | None, purpose: str) -> str | None:
    if f is None:
        return "no published COSMO file"
    if f.readiness not in ALLOWED_READINESS[purpose]:
        return f"COSMO file readiness '{f.readiness}' not allowed in a {purpose} run"
    return None


# Probe failures that say something about the species' file, not about the installation.
SPECIES_FAILURE_CATEGORIES = ("persistent", "invalid_output", "no_out_file")


def failed_probes(previous: dict[str, dict]) -> dict[tuple[str, str], str]:
    """(level, cosmo sha256) -> reason, for probes that failed because of the species' file.

    Setup, license, launch (e.g. Rosetta) and timeout failures do not exclude a species.
    """
    out: dict[tuple[str, str], str] = {}
    for row in previous.values():
        if row.get("kind") != "probe" or row.get("status") not in ("failed", "invalid_output"):
            continue
        reason = row.get("reason", "")
        if row.get("status") == "failed" and not reason.startswith(SPECIES_FAILURE_CATEGORIES):
            continue
        sha = row.get("probe_sha256")
        if sha:
            out[(row["level"], sha)] = row.get("reason", "probe failed")
    return out


# --- planning ---------------------------------------------------------------------------------


def _fingerprint(job: PlannedNativeJob, software: Software, registry: CosmothermRegistry) -> str:
    payload = {
        "inp": job.inp_text,
        "files": sorted((f.path.as_posix(), f.sha256) for f in job.files),
        "ctd": software.ctd.get(job.level),
        "ctd_sha256": software.ctd_sha256.get(job.level),
        "executable_sha256": software.executable_sha256,
        # The registry affects a calculation only through the rendered input, which is
        # hashed above; its documentation edits must not invalidate finished jobs.
        "expect": job.expect,
    }
    return sha256_bytes(json.dumps(payload, sort_keys=True).encode("utf-8"))


def _deck(software: Software, level: str, title: str, files: list[CosmoFile], flags=()):
    names = [f.species_id if f.origin == "project" else f"ref_{f.species_id}" for f in files]
    return InputDeck(
        ctd=software.ctd[level],
        parameter_directory=software.parameter_directory,
        license_directory=software.license_directory,
        title=title,
        compounds=[
            CompoundLine(n, f.path, f.conformers) for n, f in zip(names, files, strict=True)
        ],
        mixtures=[],
        global_flags=list(flags),
    )


def _medium_tag(m: Medium) -> str:
    return m.medium_id.replace("@", "_").replace(".", "-")


def plan_native(
    *,
    run_cfg: RunConfig,
    lib: Library,
    resolver: CompositionResolver,
    registry: CosmothermRegistry,
    software: Software,
    files: dict[str, dict[str, CosmoFile]],
    species_ids: list[str],
    levels: list[str],
    previous: dict[str, dict] | None = None,
) -> NativePlan:
    purpose = run_cfg.purpose
    modes = run_cfg.modes
    plan = NativePlan(run_cfg.name, purpose, levels)
    plan.media = plan_media(run_cfg, resolver)
    bad_probes = failed_probes(previous or {})
    for level in levels:
        lv_files = files.get(level, {})
        ctd_problem = None
        if level in BLOCKED_LEVELS:
            ctd_problem = BLOCKED_LEVELS[level]
        elif level in SENSITIVITY_LEVELS and purpose != "qualification":
            # Metal-radius sensitivity files are never production files (spec 5.5 exception,
            # user decision 2026-12-05); they run only in diagnostic qualification runs.
            ctd_problem = (
                f"{level} is a sensitivity level: allowed only with purpose: qualification"
            )
        elif level not in software.ctd_sha256:
            ctd_problem = f"parameter file {software.ctd.get(level)} not found"
        excluded: dict[str, str] = {}
        usable: dict[str, CosmoFile] = {}
        for sid in species_ids:
            f = lv_files.get(sid)
            why = _gate(f, purpose)
            if (
                why is None
                and f is not None
                and f.readiness == "validated"
                and f.qualified_ctd_sha256 != software.ctd_sha256.get(level)
            ):
                why = "stale: parameter file changed since qualification"
            if why is None and f is not None and (level, f.sha256) in bad_probes:
                why = f"native probe failed: {bad_probes[(level, f.sha256)]}"
            if why:
                excluded[sid] = why
            else:
                usable[sid] = f  # type: ignore[assignment]
        plan.excluded[level] = excluded

        def blocked(kind, jid, reason, species=None, medium=None, level=level):
            plan.jobs.append(
                PlannedNativeJob(jid, kind, level, species, medium, "blocked", reason, None, [], {})
            )

        # Probes: one per species (water first, it is the probe solvent).
        water = usable.get(PROBE_SOLVENT) or None
        for sid in species_ids:
            jid = f"{level}.probe.{sid}"
            if ctd_problem:
                blocked("probe", jid, ctd_problem, sid)
                continue
            if sid not in usable:
                blocked("probe", jid, excluded.get(sid, "not usable"), sid)
                continue
            if water is None:
                blocked(
                    "probe",
                    jid,
                    f"probe solvent {PROBE_SOLVENT}: {excluded.get(PROBE_SOLVENT, 'not selected')}",
                    sid,
                )
                continue
            fl = [water] if sid == PROBE_SOLVENT else [water, usable[sid]]
            deck = _deck(software, level, f"probe {sid} at {level}", fl, ["sprf"])
            deck.mixtures.append(
                simple_mixture(deck, PROBE_TEMPERATURE_K, {PROBE_SOLVENT: 1.0}, "probe")
            )
            _add(
                plan,
                registry,
                software,
                PlannedNativeJob(
                    jid,
                    "probe",
                    level,
                    sid,
                    None,
                    "ready",
                    "",
                    deck,
                    fl,
                    {
                        "mixtures": [
                            {
                                "T_K": PROBE_TEMPERATURE_K,
                                "compounds": [c.name for c in deck.compounds],
                            }
                        ],
                        "probe_sha256": usable[sid].sha256,
                        "sigma_profile": True,
                    },
                ),
            )

        # Benchmarks against licensed COSMObase files.
        cb_dir = registry.data.cosmobase.directories.get(level)
        for sid, ref_name in registry.data.cosmobase.references.items():
            if sid not in species_ids:
                continue
            jid = f"{level}.benchmark.{sid}"
            if ctd_problem:
                blocked("benchmark", jid, ctd_problem, sid)
                continue
            ref = find_cosmobase(software.cosmobase_directory, cb_dir or "", ref_name)
            if sid not in usable or water is None:
                blocked("benchmark", jid, excluded.get(sid) or "probe solvent unusable", sid)
                continue
            if ref is None:
                blocked(
                    "benchmark",
                    jid,
                    f"COSMObase file {ref_name} not found under "
                    f"{software.cosmobase_directory}/{cb_dir}",
                    sid,
                )
                continue
            ref_file = CosmoFile(sid, level, ref, sha256_file(ref), "reference", "cosmobase")
            fl = [water, ref_file] if sid == PROBE_SOLVENT else [water, usable[sid], ref_file]
            deck = _deck(software, level, f"benchmark {sid} vs COSMObase {ref_name}", fl, ["sprf"])
            deck.mixtures.append(
                simple_mixture(deck, PROBE_TEMPERATURE_K, {PROBE_SOLVENT: 1.0}, "benchmark")
            )
            job = PlannedNativeJob(
                jid,
                "benchmark",
                level,
                sid,
                None,
                "ready",
                "",
                deck,
                fl,
                {
                    "mixtures": [
                        {"T_K": PROBE_TEMPERATURE_K, "compounds": [c.name for c in deck.compounds]}
                    ],
                    "pair": [sid, f"ref_{sid}"],
                    "reference": ref_name,
                    "sigma_profile": True,
                },
            )
            job.depends_on = [f"{level}.probe.{sid}"]
            _add(plan, registry, software, job)

        # Medium jobs.
        solutes = [s for s in species_ids if s in usable]
        want_affinity = modes.get("affinity") or modes.get("transfer") or modes.get("activity")
        for m in plan.media:
            tag = _medium_tag(m)
            kinds = []
            if want_affinity:
                kinds.append("affinity")
            if modes.get("idac") or modes.get("activity"):
                kinds.append("gamma")
            if modes.get("salt"):
                kinds.append("salt")
            for kind in kinds:
                jid = f"{level}.{kind}.{tag}"
                if ctd_problem:
                    blocked(kind, jid, ctd_problem, medium=m)
                    continue
                if not m.usable:
                    blocked(kind, jid, f"medium blocked: {m.blocked_reason}", medium=m)
                    continue
                missing = {
                    c: excluded.get(c, "not selected in the run")
                    for c in m.mole_fractions
                    if c not in usable
                }
                if missing:
                    blocked(kind, jid, f"solvent constituent(s) unusable: {missing}", medium=m)
                    continue
                order = list(dict.fromkeys([*m.mole_fractions, *solutes]))
                fl = [usable[s] for s in order]
                flags = ["spot"] if kind == "affinity" and modes.get("sigma_potential") else []
                deck = _deck(software, level, f"{kind} in {m.medium_id} at {level}", fl, flags)
                expect: dict = {"medium": m.medium_id, "T_K": m.temperature_k}
                if kind == "affinity":
                    deck.mixtures.append(
                        simple_mixture(deck, m.temperature_k, m.mole_fractions, m.medium_id)
                    )
                    expect["mixtures"] = [
                        {"T_K": m.temperature_k, "compounds": [c.name for c in deck.compounds]}
                    ]
                    expect["sigma_potential"] = bool(flags)
                elif kind == "gamma":
                    deck.mixtures.append(
                        gamma_line(deck, m.temperature_k, m.mole_fractions, m.medium_id)
                    )
                else:
                    salts = []
                    neutral = []
                    for salt in sorted(lib.salts.values(), key=lambda s: s.salt_id):
                        if salt.metal_species not in usable or salt.selection == "deferred":
                            continue
                        if not all(c in usable for c in salt.components):
                            continue
                        if len(salt.components) == 1:
                            # A one-component "salt" makes COSMOtherm ignore the salt option
                            # and fall back to plain solubility with a QSPR DGfus (native
                            # 2026 output). The neutral complex's descriptor is its own Mu.
                            neutral.append(salt.salt_id)
                            continue
                        deck.mixtures.append(
                            salt_solubility(
                                deck,
                                m.temperature_k,
                                m.mole_fractions,
                                dict(salt.components),
                                salt.salt_id,
                            )
                        )
                        shared = sorted(c for c in salt.components if c in m.mole_fractions)
                        salts.append(
                            {
                                "salt_id": salt.salt_id,
                                "components": dict(salt.components),
                                "shared_with_solvent": shared,
                            }
                        )
                    if not salts:
                        blocked(kind, jid, "no salt with all components usable", medium=m)
                        continue
                    expect["salts"] = salts
                    expect["neutral_salts_from_affinity"] = neutral
                job = PlannedNativeJob(jid, kind, level, None, m, "ready", "", deck, fl, expect)
                # A medium job runs only after every compound in it passed its probe.
                job.depends_on = [f"{level}.probe.{c.name}" for c in deck.compounds]
                _add(plan, registry, software, job)
    return plan


def _add(plan, registry, software, job: PlannedNativeJob) -> None:
    job.inp_text = job.deck.render(registry) if job.deck else ""
    job.fingerprint = _fingerprint(job, software, registry)
    plan.jobs.append(job)
