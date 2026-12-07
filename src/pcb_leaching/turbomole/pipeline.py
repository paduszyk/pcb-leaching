"""TURBOMOLE planning, input preparation, execution and COSMO library publication.

Workflow (spec 5.2, 10, 12):

``plan``     resolve species x candidate x level into stage jobs (no files, no programs)
``prepare``  write native inputs and register jobs in the run manifest
``run``      execute ready jobs in private attempt directories and validate them
``collect``  choose the lowest-energy valid candidate per species and level and publish it
             to ``library/cosmo/<LEVEL>/`` with provenance (status ``unverified`` until the
             COSMOtherm qualification of Milestone 2)

Planning, preparing and collecting never start a licensed program.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import time
from collections.abc import Callable
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from dataclasses import asdict, dataclass, field
from pathlib import Path

from pcb_leaching.errors import PcbLeachingError
from pcb_leaching.execution.manifest import Manifest, now
from pcb_leaching.execution.process import reset_stop_flag, run_command, terminate_all
from pcb_leaching.library.loader import Library
from pcb_leaching.provenance import sha256_bytes, sha256_file
from pcb_leaching.structures.build import LoadedCandidate
from pcb_leaching.structures.geometry import from_xyz
from pcb_leaching.turbomole.basisdata import EvidenceStore
from pcb_leaching.turbomole.environment import TurbomoleEnvironment
from pcb_leaching.turbomole.inputs import InputBlocked, StageInput, build_stage_input
from pcb_leaching.turbomole.native import NativeFormatError, parse_coord
from pcb_leaching.turbomole.protocols import LoadedRegistry, ResolvedStage
from pcb_leaching.turbomole.radii import load_metal_radii
from pcb_leaching.turbomole.validate import validate_stage

BACKEND = "turbomole"
JOB_SCHEMA = 1
LIBRARY_SCHEMA = 1
# One plain attempt plus one per SCF rescue step of the registry (two steps).
MAX_ATTEMPTS_DEFAULT = 3
# Failure categories retried automatically within a run (up to max_attempts). Other failures
# (process, missing output, identity, charge, COSMO file) are not transient and need a look.
RETRYABLE_CATEGORIES = (
    "scf_failed",
    "scf_not_converged",
    "electronic_state_changed",
    "geometry_not_converged",
)
# Categories after which an optimization continues from the last geometry of the attempt.
RESTARTABLE_CATEGORIES = ("geometry_not_converged", "process_interrupted", "interrupted")
# Job-spec keys recorded for provenance but excluded from the job fingerprint, so adding
# unrelated reference jobs or re-harvesting does not invalidate completed calculations.
# radius_set and geometry_source describe where the radii and coordinates came from; the
# values themselves are in the control and coord inputs, which the fingerprint covers.
PROVENANCE_ONLY = {"evidence_store_fingerprint", "block_sources", "radius_set", "geometry_source"}


@dataclass
class PlannedJob:
    job_id: str
    species_id: str
    candidate_id: str
    stage: ResolvedStage
    levels: set[str]
    depends_on: list[str]
    fingerprint: str
    status: str  # "ready" or "blocked"
    reason: str
    stage_input: StageInput | None
    job_spec: dict


@dataclass
class Plan:
    run: str
    jobs: dict[str, PlannedJob] = field(default_factory=dict)
    targets: dict[tuple[str, str], list[str]] = field(default_factory=dict)  # (species, level)
    blocked_species: dict[tuple[str, str], str] = field(default_factory=dict)

    def summary(self) -> dict:
        by_stage: dict[str, dict[str, int]] = {}
        for j in self.jobs.values():
            d = by_stage.setdefault(j.stage.key, {"ready": 0, "blocked": 0})
            d[j.status] += 1
        reasons: dict[str, int] = {}
        for j in self.jobs.values():
            if j.status == "blocked":
                reasons[j.reason] = reasons.get(j.reason, 0) + 1
        return {
            "run": self.run,
            "species": len({s for s, _ in self.targets} | {s for s, _ in self.blocked_species}),
            "levels": sorted(
                {lv for _, lv in self.targets} | {lv for _, lv in self.blocked_species}
            ),
            "candidates": len({(j.species_id, j.candidate_id) for j in self.jobs.values()}),
            "jobs": len(self.jobs),
            "jobs_by_stage": by_stage,
            "blocked_job_reasons": dict(sorted(reasons.items(), key=lambda kv: -kv[1])),
            "blocked_species_levels": {
                f"{s}@{lv}": r for (s, lv), r in sorted(self.blocked_species.items())
            },
        }


def job_id_for(species_id: str, candidate_id: str, stage: ResolvedStage) -> str:
    return f"{species_id}__{candidate_id}__{stage.key}"


def plan_jobs(
    *,
    run_name: str,
    lib: Library,
    species_ids: list[str],
    levels: list[str],
    candidates: dict[str, list[LoadedCandidate]],
    blocked_structures: dict[str, str],
    registry: LoadedRegistry,
    store: EvidenceStore,
    library_dir: Path | None = None,
) -> Plan:
    plan = Plan(run_name)
    common = registry.registry.common
    base_entries: dict[str, dict] = {}
    for sid in species_ids:
        sp = lib.species[sid]
        for level in levels:
            proto = registry.protocol(level)
            if proto.status == "blocked":
                plan.blocked_species[(sid, level)] = "protocol blocked: " + proto.blocked_reasons[0]
                continue
            if sid not in candidates:
                plan.blocked_species[(sid, level)] = blocked_structures.get(
                    sid, "no starting structures; run 'pcb-leaching library build'"
                )
                continue
            final_key = registry.resolve(level, proto.final_stage).key
            chain0 = registry.chain(level)
            first = chain0[0].spec
            source: GeometrySource | None = None
            override: dict[str, float] = {}
            label = ""
            if first.geometry_from_level:
                source, why = _geometry_source(
                    library_dir, first.geometry_from_level, sid, candidates[sid], base_entries
                )
                if source is None:
                    plan.blocked_species[(sid, level)] = why
                    continue
            if (
                first.radius_set
                and sp.metal
                and load_metal_radii().data.sets[first.radius_set].override
            ):
                why = load_metal_radii().unconfirmed_reason(sp.metal, sp.oxidation_state or 0)
                if why:
                    plan.blocked_species[(sid, level)] = why
                    continue
                try:
                    override = {
                        sp.metal: load_metal_radii().radius(
                            first.radius_set, sp.metal, sp.oxidation_state or 0
                        )
                    }
                except PcbLeachingError as exc:
                    plan.blocked_species[(sid, level)] = str(exc)
                    continue
                label = f"literature ({first.radius_set})"
            targets = plan.targets.setdefault((sid, level), [])
            for lc in candidates[sid]:
                c = lc.candidate
                if source is not None and c.candidate_id != source.candidate_id:
                    continue  # only the candidate selected at the geometry's level
                monatomic = c.kind == "monatomic"
                chain = registry.chain(level)
                if monatomic:
                    chain = [s for s in chain if s.key == final_key]
                prev: PlannedJob | None = None
                for rs in chain:
                    jid = job_id_for(sid, c.candidate_id, rs)
                    if jid in plan.jobs:
                        plan.jobs[jid].levels.add(level)
                        prev = plan.jobs[jid]
                        if rs.key == final_key:
                            targets.append(jid)
                        continue
                    dependent = prev is not None
                    reason, si = "", None
                    if prev is not None and prev.status == "blocked":
                        reason = f"dependency {prev.job_id} blocked"
                    else:
                        try:
                            si = build_stage_input(
                                stage=rs,
                                common=common,
                                store=store,
                                title=jid,
                                atoms=None
                                if dependent
                                else (source.atoms if source and not monatomic else lc.atoms),
                                elements=c.elements,
                                charge=sp.charge,
                                multiplicity=c.multiplicity,
                                monatomic=monatomic,
                                radius_override=override,
                                radius_override_label=label,
                            )
                        except InputBlocked as exc:
                            reason = str(exc)
                    spec = _job_spec(
                        sp_charge=sp.charge,
                        cand=c,
                        rs=rs,
                        common_functional=common.functional,
                        si=si,
                        registry=registry,
                        depends_on=[prev.job_id] if prev else [],
                        dependency_fingerprint=prev.fingerprint if prev else None,
                        store=store,
                    )
                    if rs.spec.radius_set:
                        spec["radius_set"] = load_metal_radii().provenance(rs.spec.radius_set)
                    if source is not None and not dependent:
                        spec["geometry_source"] = source.provenance()
                    fp_payload = {
                        "schema": JOB_SCHEMA,
                        # Provenance of the evidence does not define the calculation: the
                        # inputs themselves (control, basis, auxbasis, coord) do.
                        "spec": {k: v for k, v in spec.items() if k not in PROVENANCE_ONLY},
                        "inputs": None
                        if si is None
                        else {
                            "control": si.control,
                            "basis": si.basis,
                            "auxbasis": si.auxbasis,
                            "coord": si.coord,
                        },
                        "dependency_fingerprint": prev.fingerprint if prev else None,
                    }
                    fingerprint = sha256_bytes(json.dumps(fp_payload, sort_keys=True).encode())
                    job = PlannedJob(
                        job_id=jid,
                        species_id=sid,
                        candidate_id=c.candidate_id,
                        stage=rs,
                        levels={level},
                        depends_on=[prev.job_id] if prev else [],
                        fingerprint=fingerprint,
                        status="blocked" if reason else "ready",
                        reason=reason,
                        stage_input=si,
                        job_spec=spec,
                    )
                    plan.jobs[jid] = job
                    prev = job
                    if rs.key == final_key:
                        targets.append(jid)
    return plan


@dataclass(frozen=True)
class GeometrySource:
    """Final coordinates of a published library entry, reused by another protocol.

    A sensitivity protocol runs a single point on them; the amended production protocol
    (BP_TZVP_MR) starts its optimization from them.
    """

    level: str
    candidate_id: str
    atoms: list
    coord_sha256: str
    cosmo_sha256: str
    source: dict

    def provenance(self) -> dict:
        return {
            "level": self.level,
            "candidate_id": self.candidate_id,
            "coord_sha256": self.coord_sha256,
            "cosmo_sha256": self.cosmo_sha256,
            "source": self.source,
        }


def _geometry_source(
    library_dir: Path | None,
    level: str,
    sid: str,
    cands: list[LoadedCandidate],
    cache: dict[str, dict],
) -> tuple[GeometrySource | None, str]:
    """The published entry of ``sid`` at ``level`` and its final geometry, or a reason."""
    if library_dir is None:
        return None, f"geometry from {level} needs the library directory"
    if level not in cache:
        mpath = library_dir / "cosmo" / level / "manifest.json"
        cache[level] = (
            json.loads(mpath.read_text(encoding="utf-8")).get("entries", {})
            if mpath.is_file()
            else {}
        )
    entry = cache[level].get(sid)
    if entry is None:
        return None, f"no published {level} library entry to take the geometry from"
    cid = entry.get("candidate_id")
    cand = next((lc for lc in cands if lc.candidate.candidate_id == cid), None)
    if cand is None:
        return None, f"the published {level} candidate {cid!r} is not among the current seeds"
    if cand.candidate.kind == "monatomic":
        return GeometrySource(
            level, cid, cand.atoms, "", entry.get("cosmo_sha256", ""), entry.get("source", {})
        ), ""
    name = entry.get("coord_file")
    path = library_dir / "cosmo" / level / name if name else None
    if path is None or not path.is_file():
        return None, f"published {level} entry has no final coordinate file"
    digest = sha256_file(path)
    if entry.get("final_coord_sha256") and digest != entry["final_coord_sha256"]:
        return None, f"{path.name} changed since publication (sha256 mismatch)"
    try:
        atoms = parse_coord(path.read_text(encoding="utf-8"))
    except NativeFormatError as exc:
        return None, f"{path.name}: {exc}"
    if [a.element for a in atoms] != list(cand.candidate.elements):
        return None, f"{path.name}: atom order differs from candidate {cid!r}"
    return (
        GeometrySource(
            level, cid, atoms, digest, entry.get("cosmo_sha256", ""), entry.get("source", {})
        ),
        "",
    )


def _job_spec(
    *,
    sp_charge: int,
    cand,
    rs: ResolvedStage,
    common_functional: str,
    si: StageInput | None,
    registry: LoadedRegistry,
    depends_on: list[str],
    dependency_fingerprint: str | None,
    store: EvidenceStore,
) -> dict:
    spec = rs.spec
    optimize = spec.geometry == "optimize" and cand.kind != "monatomic"
    return {
        "schema": JOB_SCHEMA,
        "species_id": cand.species_id,
        "candidate_id": cand.candidate_id,
        "stage": rs.key,
        "protocol_registry_sha256": registry.sha256,
        "evidence": spec.evidence,
        "evidence_store_fingerprint": store.fingerprint(),
        "mode": "optimize" if optimize else "single_point",
        "commands": si.commands if si else [],
        "stdout": si.stdout_name if si else ("jobex.out" if optimize else "ridft.out"),
        "charge": sp_charge,
        "electrons": asdict(si.electrons) if si else None,
        "cosmo_out": spec.cosmo_out,
        "require_fine_cavity": spec.require_fine_cavity,
        "basis_label": spec.basis,
        "functional": common_functional,
        "block_hashes": si.block_hashes if si else {},
        "radii": si.radii if si else {},
        "radius_quality": si.radius_quality if si else {},
        "block_sources": si.block_sources if si else {},
        "ecp": si.ecp if si else {},
        "depends_on": depends_on,
        "depends_on_fingerprint": dependency_fingerprint,
        "seed": {"xyz_file": cand.xyz_file, "xyz_sha256": cand.xyz_sha256},
        "identity": {
            "kind": cand.kind,
            "bonds": [list(b) for b in cand.bonds],
            "metal_index": cand.metal_index,
            "donors": cand.donors,
            "seed_shape": cand.geometry_id if cand.kind == "complex" else None,
        },
    }


# --- prepare ---------------------------------------------------------------------------------


def _write_if_changed(path: Path, text: str) -> None:
    if path.is_file() and path.read_text(encoding="utf-8") == text:
        return
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8", newline="\n")
    os.replace(tmp, path)


def prepare(plan: Plan, run_dir: Path, manifest: Manifest) -> dict[str, int]:
    """Write native inputs for every ready job and register all jobs in the manifest."""
    jobs_dir = run_dir / "turbomole" / "jobs"
    counts = {"ready": 0, "blocked": 0, "unchanged": 0, "outdated": 0}
    for jid in sorted(plan.jobs):
        j = plan.jobs[jid]
        workdir = jobs_dir / jid
        old = manifest.get(jid)
        status = manifest.upsert_planned(
            job_id=jid,
            backend=BACKEND,
            kind=j.stage.key,
            species_id=j.species_id,
            candidate_id=j.candidate_id,
            stage=j.stage.key,
            levels=j.levels,
            depends_on=j.depends_on,
            fingerprint=j.fingerprint,
            status="ready" if j.status == "ready" else "blocked",
            reason=j.reason,
            workdir=str(workdir.relative_to(run_dir)),
        )
        if old is not None and old.fingerprint != j.fingerprint and old.status == "completed":
            counts["outdated"] += 1
        if j.status == "blocked":
            counts["blocked"] += 1
            continue
        assert j.stage_input is not None
        inp = workdir / "input"
        inp.mkdir(parents=True, exist_ok=True)
        si = j.stage_input
        _write_if_changed(inp / "control", si.control)
        _write_if_changed(inp / "basis", si.basis)
        _write_if_changed(inp / "auxbasis", si.auxbasis)
        if si.coord is not None:
            _write_if_changed(inp / "coord", si.coord)
        elif (inp / "coord").exists():
            (inp / "coord").unlink()
        _write_if_changed(
            inp / "job.json",
            json.dumps({**j.job_spec, "job_id": jid, "fingerprint": j.fingerprint}, indent=1)
            + "\n",
        )
        if status == "completed":
            counts["unchanged"] += 1
        else:
            counts["ready"] += 1
    manifest.export_csv(run_dir / "manifest.csv")
    return counts


# --- run -------------------------------------------------------------------------------------


@dataclass
class RunOptions:
    workers: int = 1
    timeout_s: float | None = None
    retry_failed: bool = False
    auto_retry: bool = True  # retry RETRYABLE_CATEGORIES within this run
    force: bool = False
    max_attempts: int = MAX_ATTEMPTS_DEFAULT
    only: set[str] | None = None  # restrict to these job ids
    scf_rescue: tuple[dict, ...] = ()  # ladder from the protocol registry


def _runnable_status(status: str, opts: RunOptions) -> bool:
    if status in ("ready", "planned", "interrupted"):
        return True
    if status in ("failed", "invalid_output") and opts.retry_failed:
        return True
    return status == "completed" and opts.force


RUNTIME_BLOCK_REASONS = ("dependency did not complete validly", "dependency not completed")


def is_run_candidate(job, opts: RunOptions) -> bool:
    """Whether ``run`` considers the job. Jobs blocked at run time because a dependency had
    not completed are reconsidered (their dependency may have completed since); jobs blocked
    by the plan are not."""
    if job.status == "blocked":
        return job.reason in RUNTIME_BLOCK_REASONS
    return _runnable_status(job.status, opts)


def counted_attempts(attempts: list[dict]) -> int:
    """Attempts that count toward ``max_attempts``: interrupted ones (user stop, coordinator
    loss) are not a verdict on the calculation and do not use up the budget."""
    return sum(1 for a in attempts if a.get("status") not in ("interrupted", "running"))


def _category(reason: str) -> str:
    return reason.split(":", 1)[0].strip() if reason else ""


def _is_optimization(run_dir: Path, job) -> bool:
    if job.depends_on:
        return False
    try:
        spec = json.loads((run_dir / job.workdir / "input" / "job.json").read_text("utf-8"))
    except (OSError, ValueError):
        return False
    return spec.get("mode") == "optimize"


def restart_coord(
    run_dir: Path, workdir: str, attempts: list[dict], input_coord: Path
) -> Path | None:
    """Final ``coord`` of the latest attempt if the optimization can continue from it.

    Only for attempts that stopped before geometry convergence (cycle limit or interruption).
    The coordinates must parse and keep the atom order and elements of the prepared input, so
    a restart changes only the starting point, never the system or the protocol (convergence
    criteria and cycle limit come from the unchanged control file and jobex arguments).
    """
    from pcb_leaching.turbomole.native import NativeFormatError, parse_coord

    if not attempts or not input_coord.is_file():
        return None
    last = attempts[-1]
    if (
        _category(str(last.get("reason", ""))) not in RESTARTABLE_CATEGORIES
        and last.get("status") != "interrupted"
    ):
        return None
    coord = run_dir / workdir / "attempts" / f"{int(last['attempt']):04d}" / "coord"
    if not coord.is_file():
        return None
    try:
        text = coord.read_text(encoding="utf-8")
        if "$end" not in text:  # partially written when the attempt was stopped
            return None
        new = parse_coord(text)
        ref = parse_coord(input_coord.read_text(encoding="utf-8"))
    except (NativeFormatError, OSError, UnicodeDecodeError):
        return None
    if [a.element for a in new] != [a.element for a in ref]:
        return None
    return coord


def apply_scf_rescue(control: Path, rescue: dict) -> None:
    """Replace the SCF convergence controls of an attempt's control file in place."""
    text = control.read_text(encoding="utf-8")
    for group in ("scfdamp", "scforbitalshift", "scfiterlimit"):
        pattern = re.compile(rf"^\${group}\b.*$", re.M)
        if not pattern.search(text):
            raise PcbLeachingError(f"control has no ${group} group to adjust")
        text = pattern.sub(f"${group}    {rescue[group]}", text, count=1)
    control.write_text(text, encoding="utf-8", newline="\n")


def rescue_level(attempts: list[dict], ladder_len: int) -> int:
    """Number of earlier attempts that failed in the SCF, capped at the ladder length."""
    n = sum(1 for a in attempts if str(a.get("reason", "")).startswith(("scf_", "electronic")))
    return min(n, ladder_len)


def _execute(
    job_id: str,
    attempt: int,
    run_dir: Path,
    structures_dir: Path,
    env: TurbomoleEnvironment,
    timeout_s: float | None,
    dependency_coord: Path | None,
    scf_rescue: dict | None = None,
    restart_from: Path | None = None,
) -> tuple[str, str, float, list[int | None], dict]:
    """Worker: run one attempt and validate it. Touches only its own attempt directory.

    ``restart_from`` is the final ``coord`` of an earlier attempt of the same optimization
    that stopped before convergence; the attempt continues from it.
    """
    start = time.monotonic()
    workdir = run_dir / "turbomole" / "jobs" / job_id
    attempt_dir = workdir / "attempts" / f"{attempt:04d}"
    attempt_dir.mkdir(parents=True, exist_ok=False)
    job = json.loads((workdir / "input" / "job.json").read_text(encoding="utf-8"))
    for name in ("control", "basis", "auxbasis", "coord"):
        src = workdir / "input" / name
        if src.is_file():
            shutil.copy2(src, attempt_dir / name)
    if dependency_coord is not None:
        shutil.copy2(dependency_coord, attempt_dir / "coord")
    restart_info = None
    if restart_from is not None and dependency_coord is None:
        restart_info = {
            "attempt_dir": str(restart_from.parent.relative_to(run_dir)),
            "coord_sha256": sha256_file(restart_from),
        }
        shutil.copy2(restart_from, attempt_dir / "coord")
    if scf_rescue:
        apply_scf_rescue(attempt_dir / "control", scf_rescue)
    codes: list[int | None] = []
    for cmd in job["commands"]:
        res = run_command(
            env.argv(cmd),
            cwd=attempt_dir,
            env=env.env,
            stdout_path=attempt_dir / job["stdout"],
            stderr_path=attempt_dir / "stderr.log",
            timeout_s=timeout_s,
        )
        codes.append(res.return_code)
        if res.return_code != 0:
            break
    seed_atoms = from_xyz((structures_dir / job["seed"]["xyz_file"]).read_text(encoding="utf-8"))
    v = validate_stage(attempt_dir, job=job, seed_atoms=seed_atoms, return_codes=codes)
    result = {
        **v.to_dict(),
        "attempt_dir": str(attempt_dir.relative_to(run_dir)),
        "turbodir": str(env.turbodir),
        "sysname": env.sysname,
        "input_fingerprint": job["fingerprint"],
        "dependency_coord_sha256": sha256_file(dependency_coord) if dependency_coord else None,
        "scf_rescue": scf_rescue,
        "restart_from": restart_info,
    }
    if any(c is None for c in codes):
        status = "interrupted" if v.category == "process_interrupted" else "failed"
    elif v.valid:
        status = "completed"
    elif v.category in ("process_failed", "missing_output"):
        status = "failed"
    else:
        status = "invalid_output"
    reason = "" if v.valid else f"{v.category}: {v.problems[0]}"
    return status, reason, time.monotonic() - start, codes, result


def run_jobs(
    *,
    run_dir: Path,
    manifest: Manifest,
    env: TurbomoleEnvironment,
    structures_dir: Path,
    opts: RunOptions,
    progress: Callable[[str, str], None] | None = None,
) -> dict[str, int]:
    stale = manifest.recover_stale()
    if stale and progress:
        progress("recovered", f"{len(stale)} job(s) left running by a previous coordinator")
    reset_stop_flag()
    rows = {j.job_id: j for j in manifest.jobs(BACKEND)}

    def budget_left(jid: str) -> bool:
        return counted_attempts(manifest.attempts(jid)) < opts.max_attempts

    todo = {
        jid
        for jid, j in rows.items()
        if (opts.only is None or jid in opts.only)
        and is_run_candidate(j, opts)
        and (budget_left(jid) or opts.force or j.status in ("ready", "planned", "blocked"))
    }
    finished: dict[str, str] = {}
    futures: dict[Future, tuple[str, int]] = {}

    def dep_state(jid: str) -> tuple[str, Path | None]:
        deps = rows[jid].depends_on
        if not deps:
            return "ok", None
        if deps[0] in todo or any(deps[0] == r for r, _ in futures.values()):
            return "wait", None  # dependency still queued, running or being retried
        dep = manifest.get(deps[0])
        if dep is None or dep.status in ("blocked", "failed", "invalid_output", "outdated"):
            return "dead", None
        if dep.status != "completed":
            return "wait", None
        spec = json.loads((run_dir / rows[jid].workdir / "input" / "job.json").read_text("utf-8"))
        if dep.fingerprint != spec.get("depends_on_fingerprint"):
            return "dead", None
        coord = run_dir / dep.result["attempt_dir"] / "coord"
        if not coord.is_file() or sha256_file(coord) != dep.result.get("final_coord_sha256"):
            return "dead", None
        return "ok", coord

    with ThreadPoolExecutor(max_workers=opts.workers) as pool:
        try:
            while todo or futures:
                launched = False
                for jid in sorted(todo):
                    if len(futures) >= opts.workers:
                        break
                    state, coord = dep_state(jid)
                    if state == "wait":
                        continue
                    todo.discard(jid)
                    if state == "dead":
                        manifest.set_status(jid, "blocked", "dependency did not complete validly")
                        finished[jid] = "blocked"
                        if progress:
                            progress(jid, "blocked")
                        continue
                    previous = manifest.attempts(jid)
                    level = rescue_level(previous, len(opts.scf_rescue))
                    rescue = opts.scf_rescue[level - 1] if level else None
                    restart = None
                    if coord is None and not opts.force and _is_optimization(run_dir, rows[jid]):
                        restart = restart_coord(
                            run_dir,
                            rows[jid].workdir,
                            previous,
                            run_dir / rows[jid].workdir / "input" / "coord",
                        )
                    n = manifest.start_attempt(jid)
                    fut = pool.submit(
                        _execute,
                        jid,
                        n,
                        run_dir,
                        structures_dir,
                        env,
                        opts.timeout_s,
                        coord,
                        rescue,
                        restart,
                    )
                    futures[fut] = (jid, n)
                    launched = True
                    if progress:
                        progress(jid, "running")
                if not futures:
                    if todo and not launched:
                        # Remaining jobs wait on dependencies that will not run now.
                        for jid in sorted(todo):
                            manifest.set_status(jid, "blocked", "dependency not completed")
                            finished[jid] = "blocked"
                        todo.clear()
                    continue
                done, _ = wait(list(futures), return_when=FIRST_COMPLETED)
                for fut in done:
                    jid, n = futures.pop(fut)
                    try:
                        status, reason, elapsed, codes, result = fut.result()
                    except Exception as exc:  # noqa: BLE001 - recorded, never hidden
                        status, reason, elapsed, codes, result = (
                            "failed",
                            f"runner_error: {exc}",
                            0.0,
                            [],
                            {},
                        )
                    manifest.finish_attempt(
                        jid,
                        n,
                        status=status,
                        reason=reason,
                        elapsed_s=elapsed,
                        return_codes=codes,
                        result=result,
                    )
                    finished[jid] = status
                    if progress:
                        progress(jid, status)
                    if (
                        opts.auto_retry
                        and status in ("failed", "invalid_output")
                        and _category(reason) in RETRYABLE_CATEGORIES
                        and budget_left(jid)
                    ):
                        todo.add(jid)
                        if progress:
                            progress(jid, "retrying")
        except KeyboardInterrupt:
            terminate_all()
            for fut, (jid, n) in list(futures.items()):
                try:
                    status, reason, elapsed, codes, result = fut.result(timeout=60)
                except Exception:  # noqa: BLE001
                    status, reason, elapsed, codes, result = "interrupted", "", 0.0, [], {}
                manifest.finish_attempt(
                    jid,
                    n,
                    status="interrupted",
                    reason="interrupted by user",
                    elapsed_s=elapsed,
                    return_codes=codes,
                    result=result,
                )
            manifest.export_csv(run_dir / "manifest.csv")
            raise
    manifest.export_csv(run_dir / "manifest.csv")
    counts: dict[str, int] = {}
    for s in finished.values():
        counts[s] = counts.get(s, 0) + 1
    return counts


# --- collect and publish ---------------------------------------------------------------------

HARTREE_KJ_MOL = 2625.4996394799  # CODATA 2018


@dataclass
class Selection:
    species_id: str
    level: str
    status: str  # "published", "unchanged", "not_calculated", "invalid", "unsupported"
    reason: str = ""
    selected: str | None = None
    alternatives: list[dict] = field(default_factory=list)


def collect(
    *,
    plan: Plan,
    run_dir: Path,
    run_name: str,
    manifest: Manifest,
    lib: Library,
    library_dir: Path,
    registry: LoadedRegistry,
    dry_run: bool = False,
) -> list[Selection]:
    results: list[Selection] = []
    for (sid, level), reason in sorted(plan.blocked_species.items()):
        results.append(Selection(sid, level, "unsupported", reason))
    for (sid, level), job_ids in sorted(plan.targets.items()):
        rows = [manifest.get(j) for j in job_ids]
        valid = [
            r for r in rows if r is not None and r.status == "completed" and r.result.get("valid")
        ]
        if not valid:
            reasons = sorted(
                {(r.status + (": " + r.reason if r.reason else "")) for r in rows if r}
            )
            status = "not_calculated"
            if rows and all(r is not None and r.status == "invalid_output" for r in rows):
                status = "invalid"
            if rows and all(
                r is not None and r.status == "blocked" and "valence electrons" in r.reason
                for r in rows
            ):
                status = "unsupported"
            results.append(Selection(sid, level, status, "; ".join(reasons)[:500]))
            continue
        valid.sort(key=lambda r: (r.result["energy_hartree"], r.candidate_id))
        best = valid[0]
        e0 = best.result["energy_hartree"]
        alts = [
            {
                "candidate_id": r.candidate_id,
                "job_id": r.job_id,
                "energy_hartree": r.result["energy_hartree"],
                "relative_kj_mol": round((r.result["energy_hartree"] - e0) * HARTREE_KJ_MOL, 3),
                "warnings": r.result.get("warnings", []),
            }
            for r in valid
        ]
        invalid = [
            {
                "candidate_id": r.candidate_id,
                "job_id": r.job_id,
                "status": r.status,
                "reason": r.reason,
            }
            for r in rows
            if r is not None and r not in valid
        ]
        sel = Selection(sid, level, "published", "", best.candidate_id, alts)
        if not dry_run:
            sel.status = _publish(
                best=best,
                level=level,
                run_dir=run_dir,
                run_name=run_name,
                lib=lib,
                library_dir=library_dir,
                registry=registry,
                alternatives=alts,
                rejected=invalid,
            )
        results.append(sel)
    backed = {(s.species_id, s.level) for s in results if s.status in ("published", "unchanged")}
    selected_species = {sid for sid, _ in plan.targets} | {sid for sid, _ in plan.blocked_species}
    for level in sorted({lv for _, lv in plan.targets} | {lv for _, lv in plan.blocked_species}):
        results.extend(
            _withdraw_unbacked(
                library_dir=library_dir,
                level=level,
                run_name=run_name,
                species=selected_species,
                backed=backed,
                dry_run=dry_run,
            )
        )
    return results


def _withdraw_unbacked(
    *,
    library_dir: Path,
    level: str,
    run_name: str,
    species: set[str],
    backed: set[tuple[str, str]],
    dry_run: bool,
) -> list[Selection]:
    """Withdraw library entries published from this run that the run no longer backs.

    An entry stays in the library only while a valid, completed job of its run supports it.
    If the job failed on a rerun, became outdated, or its run directory was rebuilt, the entry
    is moved out of the library (fail-closed, spec 5.5) into ``withdrawn/`` with the reason.
    Entries published from other runs are left alone; species outside the current selection
    are not touched.
    """
    level_dir = library_dir / "cosmo" / level
    manifest_path = level_dir / "manifest.json"
    if not manifest_path.is_file():
        return []
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    out: list[Selection] = []
    changed = False
    for sid in sorted(data.get("entries", {})):
        entry = data["entries"][sid]
        if sid not in species or (sid, level) in backed:
            continue
        if entry.get("source", {}).get("run") != run_name:
            continue
        reason = f"no valid job in run {run_name!r} supports this entry any more"
        out.append(Selection(sid, level, "withdrawn", reason, entry.get("candidate_id")))
        if dry_run:
            continue
        stamp = now().replace(":", "").replace("-", "").replace("+0000", "Z")
        wdir = level_dir / "withdrawn"
        wdir.mkdir(exist_ok=True)
        moved = []
        for name in (entry.get("cosmo_file"), entry.get("coord_file")):
            if not name or not (level_dir / name).is_file():
                continue
            dest = wdir / f"{Path(name).stem}__{stamp}{Path(name).suffix}"
            os.replace(level_dir / name, dest)
            moved.append(str(dest.relative_to(level_dir)))
        data.setdefault("withdrawn", []).append(
            {**entry, "withdrawn": now(), "withdrawn_reason": reason, "withdrawn_files": moved}
        )
        del data["entries"][sid]
        changed = True
    if changed:
        tmpm = manifest_path.with_suffix(".json.tmp")
        tmpm.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
        os.replace(tmpm, manifest_path)
    return out


def _publish(
    *,
    best,
    level: str,
    run_dir: Path,
    run_name: str,
    lib: Library,
    library_dir: Path,
    registry: LoadedRegistry,
    alternatives: list[dict],
    rejected: list[dict],
) -> str:
    sp = lib.species[best.species_id]
    res = best.result
    src = run_dir / res["attempt_dir"] / res["cosmo_file"]
    if not src.is_file() or sha256_file(src) != res["cosmo_sha256"]:
        raise PcbLeachingError(f"{best.job_id}: COSMO file missing or changed since validation")
    level_dir = library_dir / "cosmo" / level
    level_dir.mkdir(parents=True, exist_ok=True)
    target = level_dir / f"{sp.id}.cosmo"
    manifest_path = level_dir / "manifest.json"
    data = (
        json.loads(manifest_path.read_text(encoding="utf-8"))
        if manifest_path.is_file()
        else {"schema": LIBRARY_SCHEMA, "level": level, "entries": {}}
    )
    proto = registry.protocol(level)
    job = json.loads((run_dir / best.workdir / "input" / "job.json").read_text(encoding="utf-8"))
    final_coord = run_dir / res["attempt_dir"] / "coord"
    entry = {
        "species_id": sp.id,
        "candidate_id": best.candidate_id,
        "formula": sp.formula,
        "charge": sp.charge,
        "multiplicity": job["electrons"]["multiplicity"],
        "electrons": job["electrons"],
        "method": "BP86 (TURBOMOLE b-p), RI-J",
        "basis": job["basis_label"],
        "ecp": job["ecp"],
        "block_hashes": job["block_hashes"],
        "cosmo_radii_a": job["radii"],
        "cosmo_radius_quality": job.get("radius_quality", {}),
        "block_sources": job.get("block_sources", {}),
        "cavity": res["cosmo_summary"].get("cavity_version"),
        "protocol": {
            "level": level,
            "final_stage": best.stage,
            "target_ctd": proto.ctd,
            "registry_sha256": registry.sha256,
            "evidence": job["evidence"],
            "evidence_store_fingerprint": job["evidence_store_fingerprint"],
            "status": proto.status,
            "radius_set": job.get("radius_set"),
            "geometry_source": job.get("geometry_source"),
        },
        "turbomole": {
            "version": res.get("turbomole_version"),
            "turbodir": res.get("turbodir"),
            "sysname": res.get("sysname"),
        },
        "energy_hartree": res["energy_hartree"],
        "energy_note": "COSMO total energy (conductor) from the published .cosmo file",
        "ssquare": res.get("ssquare"),
        "scf_rescue": res.get("scf_rescue"),
        "warnings": res.get("warnings", []),
        "identity": res.get("identity", {}),
        "cosmo_file": target.name,
        "cosmo_sha256": res["cosmo_sha256"],
        "final_coord_sha256": res.get("final_coord_sha256"),
        "input_fingerprint": best.fingerprint,
        "source": {"run": run_name, "job_id": best.job_id, "attempt_dir": res["attempt_dir"]},
        "selection": {
            "rule": (
                "lowest COSMO total energy among valid candidates of the same composition, "
                "charge and level; spin states compared by raw BP86 energies (screening "
                "approximation, spec 5.2 step 7)"
            ),
            "alternatives": alternatives,
            "rejected": rejected,
        },
        "companion_files": [],
        "companion_note": (
            "The vendor template has no gas-phase step (writeGasGeo=no), so no .energy file "
            "is produced; whether COSMOtherm property modes need one is checked in Milestone 2."
        ),
        "static_validation": "passed",
        "readiness": "unverified",
        "readiness_note": (
            "sensitivity protocol (literature metal radii): diagnostic use only, never "
            "production (spec 5.5 exception, user decision 2026-12-05)"
            if proto.status == "sensitivity"
            else "native COSMOtherm qualification pending (spec 5.5.4); amended protocol with "
            "literature metal radii (spec 5.5 amendment, user decision 2026-12-07)"
            if proto.status == "amended"
            else "native COSMOtherm qualification pending (spec 5.5.4, Milestone 2)"
        ),
        "published": now(),
    }
    old = data["entries"].get(sp.id)
    if (
        old
        and old.get("cosmo_sha256") == entry["cosmo_sha256"]
        and old.get("source") == entry["source"]
        and target.is_file()
        and sha256_file(target) == entry["cosmo_sha256"]
    ):
        return "unchanged"
    tmp = target.with_name(target.name + ".tmp")
    shutil.copyfile(src, tmp)  # byte copy; COSMO contents are never rewritten
    os.replace(tmp, target)
    if final_coord.is_file():
        shutil.copyfile(final_coord, level_dir / f"{sp.id}.coord")
        entry["coord_file"] = f"{sp.id}.coord"
    if old:
        entry["previous"] = {k: old.get(k) for k in ("cosmo_sha256", "candidate_id", "published")}
    data["entries"][sp.id] = entry
    data["entries"] = dict(sorted(data["entries"].items()))
    tmpm = manifest_path.with_suffix(".json.tmp")
    tmpm.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
    os.replace(tmpm, manifest_path)
    return "published"


def library_readiness(library_dir: Path) -> dict[str, dict[str, dict]]:
    """level -> species -> entry, for every published COSMO file whose bytes still match."""
    out: dict[str, dict[str, dict]] = {}
    root = library_dir / "cosmo"
    if not root.is_dir():
        return out
    for mpath in sorted(root.glob("*/manifest.json")):
        data = json.loads(mpath.read_text(encoding="utf-8"))
        level = data.get("level", mpath.parent.name)
        for sid, e in data.get("entries", {}).items():
            f = mpath.parent / e["cosmo_file"]
            status = e.get("readiness", "unverified")
            if not f.is_file():
                status = "not_calculated"
            elif sha256_file(f) != e["cosmo_sha256"]:
                status = "stale"
            out.setdefault(level, {})[sid] = {**e, "readiness": status}
    # Conformer ensembles published for production (Milestone 5) replace single files.
    from pcb_leaching.library.conformers import apply_ensembles

    out = apply_ensembles(out, library_dir)
    # COSMOtherm qualification (Milestone 2) may raise unverified files to validated, only
    # for the exact bytes that were qualified.
    from pcb_leaching.cosmotherm.qualify import overlay

    return overlay(out, library_dir)
