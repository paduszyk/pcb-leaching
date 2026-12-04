"""Prepare, execute and validate native COSMOtherm jobs (spec Sections 8.1 and 10).

``prepare`` writes ``job.inp`` and ``metadata.json`` per job and registers the jobs in the run
manifest (backend ``cosmotherm``). ``run`` copies the immutable ``job.inp`` into a fresh
attempt directory and starts the executable there as an argument vector
(``[cosmotherm, job.inp]``, manual Section 1.3). Before each start the compatibility gate and
the COSMO file hashes are checked again. An attempt counts as completed only when the process
exited 0, the .out file reports no error, every expected mixture result is present with SI
units, and the requested table/profile/potential files exist. Warnings are kept with the
attempt; they are reviewed during qualification, never dropped.
"""

from __future__ import annotations

import errno
import json
import os
import shutil
import sys
import xml.etree.ElementTree as ET
from collections.abc import Callable
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from dataclasses import dataclass
from pathlib import Path

from pcb_leaching.cosmotherm.outfile import parse_error_codes, parse_out
from pcb_leaching.cosmotherm.planner import ALLOWED_READINESS, BACKEND, NativePlan
from pcb_leaching.cosmotherm.registry import CosmothermRegistry
from pcb_leaching.execution.manifest import Manifest
from pcb_leaching.execution.process import run_command, terminate_all
from pcb_leaching.provenance import sha256_file

INPUT_NAME = "job.inp"
T_TOLERANCE_K = 0.01  # .out prints temperatures with three decimals (manual Example 4-2)
SI_ENERGY_UNITS = {"kj/mol"}


def _workdir(job_id: str) -> str:
    return f"cosmo-rs/jobs/{job_id}"


def prepare(plan: NativePlan, run_dir: Path, manifest: Manifest) -> dict[str, int]:
    counts: dict[str, int] = {}
    for j in plan.jobs:
        wd = run_dir / _workdir(j.job_id)
        if j.status == "ready":
            wd.mkdir(parents=True, exist_ok=True)
            inp = wd / INPUT_NAME
            if not inp.is_file() or inp.read_text(encoding="utf-8") != j.inp_text:
                inp.write_text(j.inp_text, encoding="utf-8", newline="\n")
            meta = {
                "job_id": j.job_id,
                "kind": j.kind,
                "level": j.level,
                "ctd": j.deck.ctd if j.deck else None,
                "purpose": plan.purpose,
                "species_id": j.species_id,
                "medium": None
                if j.medium is None
                else {
                    "id": j.medium.medium_id,
                    "status": j.medium.status,
                    "kind": j.medium.kind,
                    "formulation_id": j.medium.formulation_id,
                    "variant": j.medium.variant,
                    "scenario": j.medium.scenario,
                    "temperature_k": j.medium.temperature_k,
                    "mole_fractions": j.medium.mole_fractions,
                    "assumptions": list(j.medium.assumptions),
                },
                "files": [
                    {
                        "compound": c.name,
                        "species_id": f.species_id,
                        "path": str(f.path),
                        "sha256": f.sha256,
                        "readiness_at_plan": f.readiness,
                        "validated_scope": f.scope,
                        "origin": f.origin,
                        **(
                            {
                                "conformers": [
                                    {"path": str(p), "sha256": sha256_file(p)}
                                    for p in f.conformers
                                ]
                            }
                            if f.conformers
                            else {}
                        ),
                    }
                    for c, f in zip(j.deck.compounds, j.files, strict=True)
                ]
                if j.deck
                else [],
                "expect": j.expect,
                "depends_on": j.depends_on,
                "fingerprint": j.fingerprint,
            }
            (wd / "metadata.json").write_text(json.dumps(meta, indent=1) + "\n", "utf-8")
        status = manifest.upsert_planned(
            job_id=j.job_id,
            backend=BACKEND,
            kind=j.kind,
            species_id=j.species_id,
            candidate_id=None,
            stage=j.medium.medium_id if j.medium else None,
            levels=[j.level],
            depends_on=j.depends_on,
            fingerprint=j.fingerprint or f"blocked:{j.reason}",
            status="ready" if j.status == "ready" else "blocked",
            reason=j.reason,
            workdir=_workdir(j.job_id),
        )
        counts[status] = counts.get(status, 0) + 1
    manifest.export_csv(run_dir / "manifest.csv")
    return counts


# --- execution -------------------------------------------------------------------------------


@dataclass
class RunOptions:
    workers: int = 1
    timeout_s: float | None = None
    retry_failed: bool = False
    force: bool = False
    only: set[str] | None = None
    purpose: str = "qualification"


def native_env() -> dict[str, str]:
    keep = ("PATH", "HOME", "USER", "LOGNAME", "LANG", "LC_ALL", "TMPDIR", "SYSTEMROOT", "TEMP")
    return {k: os.environ[k] for k in keep if k in os.environ}


def _gate_now(meta: dict, purpose: str, readiness_now: Callable[[str, str], str]) -> str | None:
    """Re-check every COSMO file immediately before execution (spec 5.5.5)."""
    for f in meta["files"]:
        for c in f.get("conformers") or [f]:
            p = Path(c["path"])
            if not p.is_file():
                return f"stale: {p} missing"
            if sha256_file(p) != c["sha256"]:
                return f"stale: {p.name} changed since planning"
        if f["origin"] == "project":
            r = readiness_now(meta["level"], f["species_id"])
            if r not in ALLOWED_READINESS[purpose]:
                return f"gate: {f['species_id']} readiness '{r}' not allowed in a {purpose} run"
    return None


def job_status_problem(path: Path) -> str | None:
    """Check COSMOtherm's own completion file (``<job>_status.xml``, seen natively in 2026).

    Every section must report ``finished`` and the finished count must equal the planned
    count. Returns None when complete, otherwise a reason.
    """
    if not path.is_file():
        return f"no {path.name}"
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as exc:
        return f"{path.name} unreadable: {exc}"
    problems = []
    for sec in ("compounds", "properties"):
        node = root.find(sec)
        if node is None:
            problems.append(f"{sec} section missing")
            continue
        if (node.findtext("status") or "").strip() != "finished":
            problems.append(f"{sec} status {node.findtext('status')!r}")
        done = node.findtext("number_read" if sec == "compounds" else "number_finished")
        if (done or "").strip() != (node.findtext("number") or "").strip():
            problems.append(f"{sec} {done}/{node.findtext('number')} finished")
        for prop in node.findall("property"):
            if (prop.findtext("status") or "").strip() != "finished":
                problems.append(f"property {prop.findtext('type')} {prop.findtext('status')!r}")
    return "; ".join(problems) or None


def validate_attempt(
    attempt_dir: Path, meta: dict, rc: int | None, registry: CosmothermRegistry
) -> tuple[str, str, dict]:
    """(status, reason, result) for a finished process."""
    stem = Path(INPUT_NAME).stem
    out_path = attempt_dir / f"{stem}.out"
    console = ""
    for name in ("stdout.log", "stderr.log"):
        p = attempt_dir / name
        if p.is_file():
            console += p.read_text(encoding="utf-8", errors="replace")
    codes = parse_error_codes(console)
    result: dict = {"attempt_dir": None, "return_code": rc, "warnings": [], "files": {}}
    if out_path.is_file():
        out = parse_out(out_path)
        codes += out.error_codes
        result["warnings"] = out.warnings
        result["error_lines"] = out.error_lines[:20]
    else:
        out = None
    if codes:
        code = codes[0]
        cat = registry.error_category(code)
        return "failed", f"{cat}: COSMOtherm error {code} ({registry.error_text(code)})", result
    if rc != 0:
        return "failed", f"process_failed: exit status {rc}", result
    if out is None:
        return "invalid_output", "no_out_file", result
    if out.has_error:
        return "failed", f"cosmotherm_error: {out.error_lines[0]}", result
    result["program"] = {"version": out.program, "build": out.build}
    result["ctd_read"] = out.ctd_read
    result["ctd_info"] = out.ctd_info
    result["notes"] = out.notes
    if out.unplaced:
        return "invalid_output", f"unplaced value lines in .out: {out.unplaced[:3]}", result
    expected_ctd = meta.get("ctd")
    if expected_ctd and out.ctd_read != expected_ctd:
        return "invalid_output", f"COSMOtherm read parameter file {out.ctd_read!r}", result
    why = job_status_problem(attempt_dir / f"{stem}_status.xml")
    if why:
        return "invalid_output", f"job status: {why}", result
    expected = meta["expect"].get("mixtures")
    if expected is not None:
        if len(out.mixtures) != len(expected):
            return (
                "invalid_output",
                f"expected {len(expected)} mixture result(s), .out has {len(out.mixtures)}",
                result,
            )
        mus = []
        for exp, got in zip(expected, out.mixtures, strict=True):
            if got.temperature_k is None or abs(got.temperature_k - exp["T_K"]) > T_TOLERANCE_K:
                return "invalid_output", f"mixture temperature {got.temperature_k} != {exp}", result
            missing = [c for c in exp["compounds"] if c not in got.mu]
            if missing:
                return "invalid_output", f"no chemical potential for {missing}", result
            units = {u.lower() for _, u in got.mu.values()}
            if not units <= SI_ENERGY_UNITS:
                return "invalid_output", f"energy units {sorted(units)}, expected kJ/mol", result
            mus.append({c: got.mu[c][0] for c in exp["compounds"]})
        result["mu_kj_mol"] = mus
    from pcb_leaching.cosmotherm.adapters import read_gamma, read_salts
    from pcb_leaching.cosmotherm.registry import classify_message

    fatal = [
        ln
        for ln in out.warnings + out.notes
        if (r := classify_message(registry, ln)) is not None and r.qualification == "error"
    ]
    if fatal:
        return "invalid_output", f"COSMOtherm message: {fatal[0]}", result
    tab_path = attempt_dir / f"{stem}.tab"
    try:
        if meta["kind"] == "gamma" and tab_path.is_file():
            read_gamma(tab_path, 1)
        if meta["kind"] == "salt" and tab_path.is_file():
            got = read_salts(tab_path)
            planned = meta["expect"].get("salts", [])
            if sorted(got) != list(range(1, len(planned) + 1)):
                return (
                    "invalid_output",
                    f"salt tables for jobs {sorted(got)}, planned {len(planned)}",
                    result,
                )
            for n, salt in enumerate(planned, start=1):
                if got[n].components != salt["components"]:
                    return (
                        "invalid_output",
                        f"salt job {n} is {got[n].native_name}, planned {salt['salt_id']}",
                        result,
                    )
    except ValueError as exc:
        return "invalid_output", f"table layout: {exc}", result
    wanted = {"out": ".out"}
    if meta["kind"] in ("affinity", "gamma", "salt"):
        wanted["tab"] = ".tab"
    if meta["expect"].get("sigma_profile"):
        wanted["prf"] = ".prf"
    if meta["expect"].get("sigma_potential"):
        wanted["pot"] = ".pot"
    for key, ext in wanted.items():
        p = attempt_dir / f"{stem}{ext}"
        if not p.is_file() or p.stat().st_size == 0:
            return "invalid_output", f"missing or empty {p.name}", result
        result["files"][key] = {"name": p.name, "sha256": sha256_file(p)}
    return "completed", "", result


def _execute(
    job_id: str,
    attempt: int,
    run_dir: Path,
    executable: Path,
    registry: CosmothermRegistry,
    timeout_s: float | None,
) -> tuple[str, str, float, list[int], dict]:
    wd = run_dir / _workdir(job_id)
    meta = json.loads((wd / "metadata.json").read_text("utf-8"))
    adir = wd / "attempts" / f"{attempt:04d}"
    adir.mkdir(parents=True, exist_ok=False)
    shutil.copy2(wd / INPUT_NAME, adir / INPUT_NAME)
    rel = adir.relative_to(run_dir).as_posix()
    try:
        res = run_command(
            [str(executable), INPUT_NAME],
            cwd=adir,
            env=native_env(),
            stdout_path=adir / "stdout.log",
            stderr_path=adir / "stderr.log",
            timeout_s=timeout_s,
        )
    except OSError as exc:
        reason = f"exec_failed: {exc}"
        if exc.errno == getattr(errno, "EBADARCH", 86) and sys.platform == "darwin":
            reason = (
                "rosetta_required: the COSMOtherm executable is x86_64 and could not start on "
                "this Mac. Install Rosetta 2 yourself ('softwareupdate --install-rosetta'); "
                "this tool does not change system settings."
            )
        return "failed", reason, 0.0, [], {"attempt_dir": rel}
    if res.interrupted:
        return "interrupted", "interrupted", res.elapsed_s, [], {"attempt_dir": rel}
    if res.timed_out:
        return "failed", "timeout", res.elapsed_s, [], {"attempt_dir": rel}
    status, reason, result = validate_attempt(adir, meta, res.return_code, registry)
    result["attempt_dir"] = rel
    if meta["kind"] == "probe":
        result["probe_sha256"] = meta["expect"].get("probe_sha256")
    return status, reason, res.elapsed_s, [res.return_code or 0], result


def _category(reason: str) -> str:
    return reason.split(":", 1)[0]


def run_jobs(
    *,
    run_dir: Path,
    manifest: Manifest,
    executable: Path,
    registry: CosmothermRegistry,
    opts: RunOptions,
    readiness_now: Callable[[str, str], str],
    progress: Callable[[str, str], None] | None = None,
) -> dict[str, int]:
    manifest.recover_stale()
    rows = {j.job_id: j for j in manifest.jobs(BACKEND)}

    def runnable(j) -> bool:
        if opts.only is not None and j.job_id not in opts.only:
            return False
        if j.status in ("ready", "planned", "interrupted"):
            return True
        if j.status == "blocked":
            return j.reason.startswith(("dependency", "stale", "gate"))
        if j.status in ("failed", "invalid_output"):
            return opts.retry_failed
        return j.status == "completed" and opts.force

    todo = {jid for jid, j in rows.items() if runnable(j)}
    finished: dict[str, str] = {}
    futures: dict[Future, tuple[str, int]] = {}

    def dep_state(jid: str) -> str:
        for dep in rows[jid].depends_on:
            if dep in todo or any(dep == r for r, _ in futures.values()):
                return "wait"
            d = manifest.get(dep)
            if d is None or d.status != "completed":
                return f"dependency {dep} is {d.status if d else 'missing'}"
        return "ok"

    with ThreadPoolExecutor(max_workers=opts.workers) as pool:
        try:
            while todo or futures:
                for jid in sorted(todo):
                    if len(futures) >= opts.workers:
                        break
                    state = dep_state(jid)
                    if state == "wait":
                        continue
                    todo.discard(jid)
                    wd = run_dir / rows[jid].workdir
                    if state != "ok":
                        manifest.set_status(jid, "blocked", state)
                        finished[jid] = "blocked"
                        continue
                    meta = json.loads((wd / "metadata.json").read_text("utf-8"))
                    why = _gate_now(meta, opts.purpose, readiness_now)
                    if why:
                        manifest.set_status(jid, "blocked", why)
                        finished[jid] = "blocked"
                        if progress:
                            progress(jid, "blocked")
                        continue
                    n = manifest.start_attempt(jid)
                    fut = pool.submit(
                        _execute, jid, n, run_dir, executable, registry, opts.timeout_s
                    )
                    futures[fut] = (jid, n)
                    if progress:
                        progress(jid, "running")
                if not futures:
                    if todo:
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
        except KeyboardInterrupt:
            terminate_all()
            for fut, (jid, n) in list(futures.items()):
                try:
                    _s, _r, elapsed, codes, result = fut.result(timeout=60)
                except Exception:  # noqa: BLE001
                    elapsed, codes, result = 0.0, [], {}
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
