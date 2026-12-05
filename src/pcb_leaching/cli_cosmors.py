"""CLI commands for native COSMOtherm jobs (``cosmo-rs`` group, spec Section 12).

``plan``, ``check``, ``prepare`` and ``extract`` never start COSMOtherm. Only ``cosmo-rs run``
does, and only after an explicit invocation.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import click

from pcb_leaching.cli import EXIT_FAILED, AppContext, _emit_json, _run_safely, cli
from pcb_leaching.cli_turbomole import (
    EXIT_INTERRUPTED,
    _levels,
    _library_dir,
    _run_dir,
    _select_species,
)
from pcb_leaching.config import load_run_config, resolve_software, run_config_path
from pcb_leaching.errors import ConfigError, PcbLeachingError
from pcb_leaching.execution.manifest import Manifest
from pcb_leaching.platform import current_platform, inspect_binary, native_compatibility_hint
from pcb_leaching.provenance import sha256_file


@cli.group("cosmo-rs")
def cosmo_rs() -> None:
    """Native COSMOtherm planning, inputs, execution and extraction."""


def _software(app: AppContext, run_cfg):
    from pcb_leaching.cosmotherm.planner import Software

    pc = app.project.config
    sw = resolve_software(pc, run=run_cfg, system=current_platform().system)
    exe = sw["cosmotherm_executable"].value
    cdir = sw["cosmotherm_parameter_directory"].value
    ldir = sw["cosmotherm_license_directory"].value
    problems = []
    for label, p, kind in (
        ("COSMOtherm executable", exe, "file"),
        ("parameter directory", cdir, "dir"),
        ("license directory", ldir, "dir"),
    ):
        if p is None:
            problems.append(f"{label} not configured")
        elif kind == "file" and not Path(p).is_file():
            problems.append(f"{label} not found: {p}")
        elif kind == "dir" and not Path(p).is_dir():
            problems.append(f"{label} not found: {p}")
    cb = None
    for cfg in (run_cfg.software, pc.software):
        if cfg is not None and cfg.cosmotherm.cosmobase_directory is not None:
            cb = cfg.cosmotherm.cosmobase_directory
            break
    if cb is None and exe is not None:
        guess = Path(exe).parent.parent / "DATABASE-COSMO"
        cb = guess if guess.is_dir() else None
    ctd = {lv: c.parameterization for lv, c in pc.levels.items()}
    ctd_sha = {}
    if cdir is not None:
        for lv, name in ctd.items():
            p = Path(cdir) / name
            if p.is_file():
                ctd_sha[lv] = sha256_file(p)
    exe_sha = sha256_file(Path(exe)) if exe is not None and Path(exe).is_file() else ""
    software = Software(
        executable=Path(exe) if exe else Path("cosmotherm"),
        executable_sha256=exe_sha,
        parameter_directory=Path(cdir) if cdir else Path("."),
        license_directory=Path(ldir) if ldir else Path("."),
        cosmobase_directory=Path(cb) if cb else None,
        ctd=ctd,
        ctd_sha256=ctd_sha,
    )
    return software, problems


def _previous(run_dir: Path) -> dict[str, dict]:
    mpath = run_dir / "manifest.sqlite"
    if not mpath.is_file():
        return {}
    out = {}
    with Manifest(mpath) as m:
        for j in m.jobs("cosmotherm"):
            meta_path = run_dir / j.workdir / "metadata.json"
            sha = None
            if meta_path.is_file():
                sha = json.loads(meta_path.read_text("utf-8"))["expect"].get("probe_sha256")
            out[j.job_id] = {
                "kind": j.kind,
                "status": j.status,
                "reason": j.reason,
                "level": (j.levels or [None])[0],
                "probe_sha256": sha,
            }
    return out


def _build(app: AppContext, run: str, level, species, purpose: str | None = None):
    from pcb_leaching.compositions.resolver import CompositionResolver, load_catalog
    from pcb_leaching.cosmotherm.planner import (
        apply_conformer_sets,
        plan_native,
        project_files,
    )
    from pcb_leaching.cosmotherm.registry import load_cosmotherm_registry
    from pcb_leaching.library.loader import load_library
    from pcb_leaching.turbomole.pipeline import library_readiness

    run_cfg = load_run_config(run_config_path(app.project.root, run))
    if purpose is not None:
        run_cfg = run_cfg.model_copy(update={"purpose": purpose})
    lib = load_library()
    ids = _select_species(lib, run_cfg.species.ids, run_cfg.species.collections, species, ())
    levels = _levels(run_cfg.levels, level)
    registry = load_cosmotherm_registry()
    software, problems = _software(app, run_cfg)
    files = apply_conformer_sets(
        project_files(library_readiness(_library_dir(app)), _library_dir(app)),
        run_cfg,
        app.project.root,
    )
    plan = plan_native(
        run_cfg=run_cfg,
        lib=lib,
        resolver=CompositionResolver(load_catalog(), lib),
        registry=registry,
        software=software,
        files=files,
        species_ids=ids,
        levels=levels,
        previous=_previous(_run_dir(app, run_cfg.name)),
    )
    return run_cfg, lib, registry, software, problems, plan


_opts = [
    click.option("--level", multiple=True, help="Restrict to level(s) enabled in the run."),
    click.option("--species", multiple=True, help="Restrict to species ID(s) in the run."),
]


def _filters(fn):
    for o in reversed(_opts):
        fn = o(fn)
    return fn


def _print_plan(plan, problems) -> None:
    s = plan.summary()
    click.echo(f"run {s['run']} (purpose: {s['purpose']}), levels {', '.join(s['levels'])}")
    if s["purpose"] == "qualification":
        click.secho(
            "qualification run: unverified library files allowed; every result is diagnostic "
            "and excluded from production datasets",
            fg="yellow",
        )
    for m in s["media"]:
        click.echo(f"  medium {m['id']:40s} {m['status']:12s} {m['T_K']:.2f} K")
    for kind, counts in s["jobs"].items():
        click.echo(f"  {kind:10s} " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))
    for lv, ex in s["excluded_species"].items():
        for sid, why in sorted(ex.items()):
            click.echo(f"  excluded at {lv}: {sid}: {why}")
    blocked = [j for j in plan.jobs if j.status == "blocked"]
    for j in blocked[:40]:
        click.echo(f"  blocked {j.job_id}: {j.reason}")
    if len(blocked) > 40:
        click.echo(f"  ... {len(blocked) - 40} more blocked job(s)")
    for p in problems:
        click.secho(f"  software: {p}", fg="red")
    click.echo(f"{s['native_jobs']} native job(s) ready, {s['blocked_jobs']} blocked")


@cosmo_rs.command("plan")
@click.argument("run")
@_filters
@click.option(
    "--purpose",
    type=click.Choice(["production", "qualification"]),
    help="Plan as if the run had this purpose (dry check of the compatibility gate).",
)
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def cosmors_plan(app: AppContext, run, level, species, purpose, as_json) -> None:
    """Plan native COSMOtherm jobs for RUN (dry; writes nothing, runs nothing)."""
    *_, problems, plan = _build(app, run, level, species, purpose)
    if as_json:
        _emit_json(
            {
                **plan.summary(),
                "software_problems": problems,
                "jobs": [
                    {"job_id": j.job_id, "status": j.status, "reason": j.reason} for j in plan.jobs
                ],
            }
        )
        return
    _print_plan(plan, problems)


@cosmo_rs.command("check")
@click.argument("run")
@_filters
@click.pass_obj
@_run_safely
def cosmors_check(app: AppContext, run, level, species) -> None:
    """Static readiness check: software, parameter files, COSMObase, gate. Runs nothing."""
    run_cfg, _lib, registry, software, problems, plan = _build(app, run, level, species)
    info = current_platform()
    exe = software.executable
    if exe.is_file():
        fmt = inspect_binary(exe)
        click.echo(f"executable: {exe} ({fmt.describe()})")
        hint = native_compatibility_hint(fmt, info)
        if hint:
            click.secho(f"  {hint}", fg="yellow")
    for lv in plan.levels:
        name = software.ctd.get(lv)
        sha = software.ctd_sha256.get(lv)
        click.echo(f"{lv}: {name} " + (f"sha256 {sha[:16]}" if sha else "NOT FOUND"))
    click.echo(f"COSMObase directory: {software.cosmobase_directory or 'not found'}")
    click.echo(f"protocol registry sha256 {registry.sha256[:16]} (manual-derived, untested)")
    _print_plan(plan, problems)
    if problems:
        sys.exit(EXIT_FAILED)


@cosmo_rs.command("prepare")
@click.argument("run")
@_filters
@click.pass_obj
@_run_safely
def cosmors_prepare(app: AppContext, run, level, species) -> None:
    """Write native .inp files and register the jobs in the run manifest."""
    from pcb_leaching.cosmotherm.runner import prepare

    run_cfg, *_rest, problems, plan = _build(app, run, level, species)
    if problems:
        raise PcbLeachingError("; ".join(problems))
    run_dir = _run_dir(app, run_cfg.name)
    with Manifest(run_dir / "manifest.sqlite") as m:
        counts = prepare(plan, run_dir, m)
    _print_plan(plan, problems)
    click.echo(f"manifest: {counts}")


@cosmo_rs.command("run")
@click.argument("run")
@_filters
@click.option("--workers", type=int)
@click.option("--timeout-minutes", type=float)
@click.option("--retry-failed", is_flag=True)
@click.option("--force", is_flag=True, help="Rerun completed jobs (never bypasses the gate).")
@click.option("--job", "job_ids", multiple=True, help="Only these job IDs.")
@click.option("--dry-run", is_flag=True)
@click.pass_obj
@_run_safely
def cosmors_run(
    app: AppContext,
    run,
    level,
    species,
    workers,
    timeout_minutes,
    retry_failed,
    force,
    job_ids,
    dry_run,
) -> None:
    """Execute prepared COSMOtherm jobs for RUN. Starts the licensed COSMOtherm program."""
    from pcb_leaching.cosmotherm.runner import RunOptions, run_jobs
    from pcb_leaching.turbomole.pipeline import library_readiness

    run_cfg, _lib, registry, software, problems, plan = _build(app, run, level, species)
    if problems:
        raise PcbLeachingError("; ".join(problems))
    run_dir = _run_dir(app, run_cfg.name)
    mpath = run_dir / "manifest.sqlite"
    if not mpath.is_file():
        raise PcbLeachingError(f"no manifest for run {run!r}; run 'cosmo-rs prepare' first")
    planned = {j.job_id: j for j in plan.jobs}
    selected = set(planned)
    if job_ids:
        unknown = sorted(set(job_ids) - selected)
        if unknown:
            raise ConfigError(f"unknown job id(s): {unknown}")
        selected = set(job_ids)
    pc = app.project.config
    with Manifest(mpath) as m:
        rows = {j.job_id: j for j in m.jobs("cosmotherm")}
        stale = [
            jid
            for jid in selected
            if jid in rows
            and planned[jid].status == "ready"
            and rows[jid].fingerprint != planned[jid].fingerprint
        ]
        if stale:
            raise PcbLeachingError(
                f"{len(stale)} job(s) differ from the current plan (e.g. {stale[0]}); "
                f"run 'cosmo-rs prepare {run}' again"
            )
        if dry_run:
            for jid in sorted(selected & set(rows)):
                click.echo(f"{rows[jid].status:15s} {jid}")
            click.echo("dry run: nothing started")
            return
        readiness = library_readiness(_library_dir(app))

        def readiness_now(lv: str, sid: str) -> str:
            return readiness.get(lv, {}).get(sid, {}).get("readiness", "not_calculated")

        opts = RunOptions(
            workers=workers or run_cfg.execution.workers or pc.execution.workers,
            timeout_s=60
            * (
                timeout_minutes
                or run_cfg.execution.timeout_minutes
                or pc.execution.timeout_minutes
                or 0
            )
            or None,
            retry_failed=retry_failed,
            force=force,
            only=selected,
            purpose=run_cfg.purpose,
        )

        def report(jid: str, status: str) -> None:
            if status != "running":
                click.echo(f"{status:15s} {jid}")

        try:
            counts = run_jobs(
                run_dir=run_dir,
                manifest=m,
                executable=software.executable,
                registry=registry,
                opts=opts,
                readiness_now=readiness_now,
                progress=report,
            )
        except KeyboardInterrupt:
            click.secho(
                "interrupted; running attempts were stopped and recorded", fg="red", err=True
            )
            sys.exit(EXIT_INTERRUPTED)
    click.echo(f"finished: {counts}")
    if any(k in counts for k in ("failed", "invalid_output", "interrupted")):
        click.echo(f"details: pcb-leaching status {run}")
        sys.exit(EXIT_FAILED)


@cosmo_rs.command("extract")
@click.argument("run")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def cosmors_extract(app: AppContext, run, as_json) -> None:
    """Parse completed native outputs into CSV datasets (never starts COSMOtherm)."""
    from pcb_leaching.cosmotherm.extract import extract
    from pcb_leaching.library.loader import load_library

    run_cfg = load_run_config(run_config_path(app.project.root, run))
    run_dir = _run_dir(app, run_cfg.name)
    mpath = run_dir / "manifest.sqlite"
    if not mpath.is_file():
        raise PcbLeachingError(f"no manifest for run {run!r}")
    with Manifest(mpath) as m:
        report = extract(run_dir, m, load_library(), run_cfg.name)
    if as_json:
        _emit_json(report)
        return
    click.echo(json.dumps(report, indent=1))
    click.echo(f"datasets: {run_dir / 'cosmo-rs' / 'extracted'}")
    if report["tab_crosscheck"]["disagree"] or report["salt_reconstruction"]["disagree"]:
        sys.exit(EXIT_FAILED)


@cosmo_rs.command("reactions")
@click.argument("run")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def cosmors_reactions(app: AppContext, run, as_json) -> None:
    """Solvation contributions of exchange reactions from extracted data (opt-in, spec 9.8).

    Reads cosmo-rs/extracted/chemical_potentials.csv and writes reaction_solvation.csv next to
    it. Exchange reactions only; never starts COSMOtherm. Run 'cosmo-rs extract' first.
    """
    import csv

    from pcb_leaching.cosmotherm.extract import _write
    from pcb_leaching.library.loader import load_library
    from pcb_leaching.thermodynamics.reactions import reaction_solvation, summary

    run_cfg = load_run_config(run_config_path(app.project.root, run))
    ex = _run_dir(app, run_cfg.name) / "cosmo-rs" / "extracted"
    src = ex / "chemical_potentials.csv"
    if not src.is_file():
        raise PcbLeachingError(f"nothing extracted for {run!r}; run 'cosmo-rs extract' first")
    with src.open(newline="", encoding="utf-8") as fh:
        rows = reaction_solvation(csv.DictReader(fh), load_library())
    _write(ex / "reaction_solvation.csv", rows)
    doc = summary(rows)
    if as_json:
        _emit_json(doc)
        return
    click.echo(json.dumps(doc, indent=1))
    click.echo(f"dataset: {ex / 'reaction_solvation.csv'}")


# --- qualification and report ------------------------------------------------------------------

from pcb_leaching.cli import library  # noqa: E402


@library.command("qualify")
@click.argument("run")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def library_qualify(app: AppContext, run, as_json) -> None:
    """Qualify published COSMO files from RUN's native COSMOtherm evidence.

    Applies the benchmark tolerances, message rules and the qualification policy to completed
    jobs and writes library/compatibility/. Never starts COSMOtherm; run 'cosmo-rs run' first.
    """
    from pcb_leaching.cosmotherm.qualify import load_policy, qualify
    from pcb_leaching.cosmotherm.registry import load_cosmotherm_registry
    from pcb_leaching.library.loader import load_library
    from pcb_leaching.turbomole.pipeline import library_readiness

    run_cfg = load_run_config(run_config_path(app.project.root, run))
    software, problems = _software(app, run_cfg)
    if problems:
        raise PcbLeachingError("; ".join(problems))
    run_dir = _run_dir(app, run_cfg.name)
    mpath = run_dir / "manifest.sqlite"
    if not mpath.is_file():
        raise PcbLeachingError(f"no manifest for run {run!r}")
    lib_dir = _library_dir(app)
    readiness = library_readiness(lib_dir)
    # Qualify the files as published, not as previously qualified.
    for entries in readiness.values():
        for e in entries.values():
            if e["readiness"] == "validated":
                e["readiness"] = "unverified"
    with Manifest(mpath) as m:
        doc = qualify(
            run_dir=run_dir,
            manifest=m,
            lib=load_library(),
            run_name=run_cfg.name,
            registry=load_cosmotherm_registry(),
            policy=load_policy(),
            readiness=readiness,
            ctd=software.ctd,
            ctd_sha256=software.ctd_sha256,
            library_dir=lib_dir,
        )
    if as_json:
        _emit_json(doc)
        return
    for lv, v in sorted(doc["levels"].items()):
        state = "qualified" if v["qualified"] else f"NOT qualified ({v['reason']})"
        click.echo(f"{lv}: {state}")
    for lv, ents in sorted(doc["entries"].items()):
        for sid, e in sorted(ents.items()):
            extra = e["scope"] or "; ".join(e["reasons"])[:110]
            click.echo(f"  {lv:14s} {sid:16s} {e['status']:11s} {extra}")
    click.echo(f"matrix: {lib_dir / 'compatibility' / 'compatibility.csv'}")


@library.command("add-conformers")
@click.argument("species_id")
@click.argument("folder", type=click.Path(path_type=Path, exists=True, file_okay=False))
@click.option("--level", default="BP_TZVP", show_default=True)
@click.option("--source", required=True, help="How the files were made (e.g. COSMOconf template).")
@click.pass_obj
@_run_safely
def library_add_conformers(app: AppContext, species_id, folder, level, source) -> None:
    """Publish FOLDER's <species>_c<k>.cosmo files as the species' conformer set at LEVEL.

    The files must match the published library file (program line, COSMO settings, radii),
    the species' formula and its charge. The set replaces the single file in planning and
    starts unverified: run the qualification run and 'library qualify' before production.
    Never starts a native program.
    """
    from pcb_leaching.library.conformers import add_ensemble

    lib_dir = _library_dir(app)
    mpath = lib_dir / "cosmo" / level / "manifest.json"
    entries = json.loads(mpath.read_text("utf-8")).get("entries", {}) if mpath.is_file() else {}
    if species_id not in entries:
        raise PcbLeachingError(f"{species_id} has no published file at {level} to replace")
    rec = add_ensemble(lib_dir, level, species_id, folder, entries[species_id], source)
    click.echo(
        f"{species_id} @ {level}: {rec['kind']} of {len(rec['conformers'])} file(s), "
        f"digest {rec['cosmo_sha256'][:12]}; unverified until qualified"
    )


@library.command("compatibility")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def library_compatibility(app: AppContext, as_json) -> None:
    """Show the compatibility matrix (status per species, level and property mode)."""
    p = _library_dir(app) / "compatibility" / "compatibility.json"
    if not p.is_file():
        raise PcbLeachingError("no compatibility matrix; run 'pcb-leaching library qualify RUN'")
    doc = json.loads(p.read_text("utf-8"))
    if as_json:
        _emit_json(doc)
        return
    click.echo(f"policy {doc['policy_decided']}, generated {doc['generated']}, run {doc['run']}")
    for lv, ents in sorted(doc["entries"].items()):
        for sid, e in sorted(ents.items()):
            modes = " ".join(f"{k}={v[0]}" for k, v in e["modes"].items())
            click.echo(f"{lv:14s} {sid:16s} {e['status']:11s} {e['scope'] or '':22s} {modes}")


@cli.command("report")
@click.argument("run")
@click.pass_obj
@_run_safely
def report_cmd(app: AppContext, run) -> None:
    """Write runs/RUN/reports/summary.md from extracted data (never starts a program)."""
    from pcb_leaching.cosmotherm.report import write_report

    run_cfg = load_run_config(run_config_path(app.project.root, run))
    run_dir = _run_dir(app, run_cfg.name)
    if not (run_dir / "cosmo-rs" / "extracted" / "extraction_report.json").is_file():
        raise PcbLeachingError(f"nothing extracted for {run!r}; run 'cosmo-rs extract' first")
    with Manifest(run_dir / "manifest.sqlite") as m:
        out = write_report(run_dir, m, run_cfg.name, run_cfg.purpose, _library_dir(app))
    click.echo(f"report: {out}")
