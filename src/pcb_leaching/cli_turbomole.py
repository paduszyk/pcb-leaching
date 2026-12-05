"""CLI commands for starting structures, TURBOMOLE jobs and COSMO library readiness.

Registered on the main ``cli`` group by :mod:`pcb_leaching.cli`. Only ``turbomole run``
starts licensed programs, and only after an explicit invocation.
"""

from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

import click

from pcb_leaching.cli import (
    EXIT_FAILED,
    AppContext,
    _emit_json,
    _run_safely,
    cli,
    library,
)
from pcb_leaching.config import (
    canonical_level,
    load_run_config,
    resolve_software,
    run_config_path,
)
from pcb_leaching.errors import ConfigError, PcbLeachingError
from pcb_leaching.execution.manifest import Manifest
from pcb_leaching.library.loader import Library, load_library
from pcb_leaching.platform import current_platform
from pcb_leaching.provenance import builtin_definition_hashes, combined_hash

EXIT_INTERRUPTED = 130


# --- paths -----------------------------------------------------------------------------------


def _library_dir(app: AppContext) -> Path:
    return app.project.project_path("library")


def _structures_dir(app: AppContext) -> Path:
    return _library_dir(app) / "structures" / "generated"


def _evidence_dir(app: AppContext) -> Path:
    return _library_dir(app) / "turbomole" / "evidence"


def _verification_path(app: AppContext) -> Path:
    return _library_dir(app) / "turbomole" / "library-verification.json"


def _turbomole_paths(app: AppContext, run_cfg=None) -> tuple[Path | None, Path | None]:
    """TURBOMOLE root and the vendor radii.cosmo next to the calculate driver."""
    sw = resolve_software(app.project.config, run=run_cfg, system=current_platform().system)
    root = sw["turbomole_root"].value
    calc = sw["turbomole_calculate"].value
    radii = Path(calc).parent / "radii.cosmo" if calc else None
    return (Path(root) if root else None), radii


def _basis_store(app: AppContext, run_cfg=None):
    from pcb_leaching.turbomole.basisdata import load_combined

    root, _radii = _turbomole_paths(app, run_cfg)
    return load_combined(_evidence_dir(app), root, _verification_path(app))


def _run_dir(app: AppContext, name: str) -> Path:
    return app.project.project_path("runs") / name


def _select_species(
    lib: Library,
    ids: list[str],
    collections: list[str],
    only: tuple[str, ...],
    coll: tuple[str, ...],
) -> list[str]:
    for c in (*collections, *coll):
        if c not in lib.collections:
            raise ConfigError(f"unknown collection {c!r}")
    for s in (*ids, *only):
        if s not in lib.species:
            raise ConfigError(f"unknown species {s!r}")
    selected: list[str] = list(dict.fromkeys(ids))
    for c in collections:
        for sp in lib.in_collection(c):
            if sp.selection == "default" and sp.id not in selected:
                selected.append(sp.id)
    if only or coll:
        narrowed = set(only)
        for c in coll:
            narrowed |= {sp.id for sp in lib.in_collection(c)}
        outside = sorted(narrowed - set(selected))
        if outside:
            raise ConfigError(
                f"--species/--collection select species outside the run configuration: {outside}"
            )
        selected = [s for s in selected if s in narrowed]
    if not selected:
        raise ConfigError("no species selected")
    return selected


def _levels(run_levels: list[str], requested: tuple[str, ...]) -> list[str]:
    if not requested:
        return run_levels
    canon = [canonical_level(x) for x in requested]
    extra = sorted(set(canon) - set(run_levels))
    if extra:
        raise ConfigError(f"--level {extra} not enabled in the run configuration {run_levels}")
    return [lv for lv in run_levels if lv in canon]


def _build_plan(app: AppContext, run: str, level, species, collection):
    from pcb_leaching.structures.build import load_candidates
    from pcb_leaching.turbomole.pipeline import plan_jobs
    from pcb_leaching.turbomole.protocols import load_registry

    run_cfg = load_run_config(run_config_path(app.project.root, run))
    lib = load_library()
    ids = _select_species(
        lib, run_cfg.species.ids, run_cfg.species.collections, species, collection
    )
    levels = _levels(run_cfg.levels, level)
    candidates, blocked = load_candidates(_structures_dir(app))
    store = _basis_store(app, run_cfg)
    if store.empty:
        click.secho(
            f"warning: no harvested native evidence in {_evidence_dir(app)}; every job will be "
            "blocked. Run 'pcb-leaching turbomole harvest <reference job directory>'.",
            fg="yellow",
            err=True,
        )
    elif store.library_problem:
        click.secho(
            f"note: installed library not used: {store.library_problem}", fg="yellow", err=True
        )
    registry = load_registry()
    plan = plan_jobs(
        run_name=run_cfg.name,
        lib=lib,
        species_ids=ids,
        levels=levels,
        candidates=candidates,
        blocked_structures=blocked,
        registry=registry,
        store=store,
        library_dir=_library_dir(app),
    )
    return run_cfg, lib, registry, plan


_filters = [
    click.option("--level", multiple=True, help="Restrict to level(s) enabled in the run."),
    click.option("--species", multiple=True, help="Restrict to species ID(s) in the run."),
    click.option("--collection", multiple=True, help="Restrict to collection(s) in the run."),
]


def filters(fn):
    for opt in reversed(_filters):
        fn = opt(fn)
    return fn


# --- library build ---------------------------------------------------------------------------


@library.command("build")
@click.option("--species", "species_ids", multiple=True, help="Only these species.")
@click.option("--collection", "collections", multiple=True, help="Only these collections.")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def library_build(app: AppContext, species_ids, collections, as_json) -> None:
    """Generate reproducible starting structures (seeds) for library species.

    Writes XYZ seeds and a manifest under <library>/structures/generated. Curated definitions
    are not modified. Seeds are not optimized structures.
    """
    from pcb_leaching.structures.build import build_structures, write_structures

    lib = load_library()
    ids = list(species_ids)
    for c in collections:
        if c not in lib.collections:
            raise ConfigError(f"unknown collection {c!r}")
        ids += [s.id for s in lib.in_collection(c)]
    for s in ids:
        if s not in lib.species:
            raise ConfigError(f"unknown species {s!r}")
    ids = list(dict.fromkeys(ids)) or list(lib.species)
    sset = build_structures(lib, ids)
    path = write_structures(sset, _structures_dir(app), combined_hash(builtin_definition_hashes()))
    summary = {
        "structures_dir": str(path.parent),
        "species_built": len(sset.candidates),
        "geometries": len(sset.files),
        "candidates": sum(len(v) for v in sset.candidates.values()),
        "blocked": sset.blocked,
    }
    if as_json:
        _emit_json(summary)
        return
    click.echo(
        f"{summary['species_built']} species, {summary['geometries']} seed geometries, "
        f"{summary['candidates']} candidates (geometry x multiplicity) -> {path.parent}"
    )
    if sset.blocked:
        reasons = Counter(sset.blocked.values())
        click.secho(f"{len(sset.blocked)} species without seeds:", fg="yellow")
        for reason, n in reasons.most_common():
            click.echo(f"  {n:3d}  {reason}")
    click.echo("Seeds are starting points for optimization, not optimized structures.")


# --- library readiness -----------------------------------------------------------------------


@library.command("metal-exposure")
@click.option("--level", "levels", multiple=True, help="Level(s); default: every published level.")
@click.option(
    "--output",
    type=click.Path(path_type=Path),
    default=None,
    help="CSV path (default <library>/analysis/metal_exposure.csv).",
)
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def library_metal_exposure(app: AppContext, levels, output, as_json) -> None:
    """Share of each published metal species' COSMO surface that belongs to the metal.

    Covered metals (share below 0.5 %) cannot be affected by the metal COSMO radius; exposed
    ones can (metal-radius extension, step R3). Read only.
    """
    from pcb_leaching.library.exposure import metal_exposure, write_csv
    from pcb_leaching.turbomole.pipeline import library_readiness

    lib = load_library()
    ready = library_readiness(_library_dir(app))
    wanted = [canonical_level(x) for x in levels] or sorted(ready)
    rows = metal_exposure(_library_dir(app), lib, wanted)
    out = output or _library_dir(app) / "analysis" / "metal_exposure.csv"
    write_csv(rows, out)
    if as_json:
        _emit_json([{**r.__dict__} for r in rows])
        return
    for lv in wanted:
        sel = [r for r in rows if r.level == lv]
        if not sel:
            continue
        cov = sum(1 for r in sel if r.class_ == "covered")
        click.echo(f"{lv}: {len(sel)} metal species, {cov} covered, {len(sel) - cov} exposed")
        for r in sorted(sel, key=lambda r: -r.metal_area_percent):
            if r.class_ == "exposed":
                click.echo(
                    f"  {r.species_id:20s} q={r.charge:+d}  "
                    f"metal area {r.metal_area_percent:6.2f} %  "
                    f"|q| {r.metal_abs_charge_percent:6.2f} %  r={r.metal_radius_a}"
                )
    click.echo(f"written: {out}")


@library.command("readiness")
@click.option("--level", "levels", multiple=True)
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def library_readiness_cmd(app: AppContext, levels, as_json) -> None:
    """Report published COSMO files per level and their readiness status."""
    from pcb_leaching.turbomole.pipeline import library_readiness

    lib = load_library()
    ready = library_readiness(_library_dir(app))
    wanted = [canonical_level(x) for x in levels] or sorted(ready) or ["BP_TZVP"]
    rows = []
    for lv in wanted:
        entries = ready.get(lv, {})
        for c in lib.collections.values():
            members = [s for s in lib.in_collection(c.id) if s.selection == "default"]
            if not members:
                continue
            counts = Counter(
                entries.get(s.id, {}).get("readiness", "not_calculated") for s in members
            )
            rows.append({"level": lv, "collection": c.id, "species": len(members), **counts})
    if as_json:
        _emit_json({"summary": rows, "entries": ready})
        return
    click.echo(f"{'level':14s} {'collection':34s} {'species':>7s}  status counts")
    for r in rows:
        counts = ", ".join(
            f"{k}={v}" for k, v in r.items() if k not in ("level", "collection", "species")
        )
        click.echo(f"{r['level']:14s} {r['collection']:34s} {r['species']:7d}  {counts}")
    click.echo(
        "'unverified' = TURBOMOLE output passed static validation; COSMOtherm qualification "
        "(Milestone 2) is still required before production use."
    )


# --- turbomole group -------------------------------------------------------------------------


@cli.group()
def turbomole() -> None:
    """TURBOMOLE reference evidence, job planning, execution and COSMO publication."""


@turbomole.command("harvest")
@click.argument("paths", nargs=-1, required=True, type=click.Path(path_type=Path, file_okay=False))
@click.option("--name", help="Evidence set name (default: name of the first directory).")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def turbomole_harvest(app: AppContext, paths, name, as_json) -> None:
    """Record native reference evidence from existing TURBOMOLE/TmoleX job directories.

    Reads control/basis/auxbasis/coord/outputs and .cosmo files; runs nothing and changes
    nothing in PATHS. Basis, auxiliary and ECP blocks are stored by content hash under
    <library>/turbomole/evidence.
    """
    import re

    from pcb_leaching.turbomole.evidence import harvest, write_harvest

    name = name or re.sub(r"[^A-Za-z0-9_.-]+", "-", Path(paths[0]).resolve().name).strip("-")
    labels = [str(Path(p)).replace(str(Path.home()), "~", 1) for p in paths]
    h = harvest([Path(p) for p in paths], labels)
    target = write_harvest(h, _evidence_dir(app), name)
    s = h.summary()
    if as_json:
        _emit_json({"evidence_file": str(target), **s})
        return
    click.echo(f"{s['jobs']} job directories, {len(s['templates'])} vendor template(s) -> {target}")
    for kind, names in s["block_coverage"].items():
        for bname, els in names.items():
            click.echo(f"  {kind:5s} {bname:12s} {' '.join(els)}")
    click.echo(f"  ECP ncore: {s['ecp_ncore']}")
    click.echo(f"  COSMO radii: {s['cosmo_radii']}")
    if s["conflicts"]:
        click.secho(f"  conflicts: {s['conflicts']}", fg="red")
    from pcb_leaching.turbomole.protocols import load_registry

    pinned = {k: v.sha256 for k, v in load_registry().registry.evidence_sources.items() if v.sha256}
    found = {t["sha256"] for t in s["templates"]}
    for key, sha in pinned.items():
        if sha in found:
            click.echo(f"  vendor template {key}: found, identical to the registry")
        else:
            click.secho(
                f"  vendor template {key}: not found unmodified in these directories "
                "(the registry settings are not re-checked against it)",
                fg="yellow",
            )


@turbomole.command("protocols")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def turbomole_protocols(app: AppContext, as_json) -> None:
    """Show the protocol registry and which elements have native evidence per stage."""
    from pcb_leaching.turbomole.protocols import load_registry

    reg = load_registry()
    store = _basis_store(app)
    lib = load_library()
    elements = sorted(
        {e for s in lib.species.values() if s.selection != "deferred" for e in s.elements}
    )
    out = {
        "registry_sha256": reg.sha256,
        "evidence_sets": store.names,
        "library": None if store.library is None else store.verification.get("turbodir"),
        "library_problem": store.library_problem,
        "protocols": {},
    }
    for pid, proto in reg.registry.protocols.items():
        stages = {}
        for sid in proto.stages:
            rs = reg.resolve(pid, sid)
            spec = rs.spec
            cov = {}
            for el in elements:
                missing = [
                    p
                    for p in (
                        store.block_problem("basis", el, spec.basis),
                        store.block_problem("jbas", el, spec.jbas),
                        store.radius_problem(el),
                    )
                    if p
                ]
                ecp = store.block("ecp", el, spec.ecp)
                cov[el] = {
                    "ready": not missing,
                    "missing": missing,
                    "ecp_ncore": ecp.block.ncore
                    if ecp and store.ecp_exists(el, spec.ecp)
                    else None,
                    "radius": store.radius(el),
                    "radius_quality": store.radius_quality(el),
                    "source": "evidence"
                    if ("basis", el, spec.basis) in store.evidence.blocks
                    else ("library" if not missing else None),
                }
            stages[sid] = {"resolved": rs.key, "basis": spec.basis, "coverage": cov}
        out["protocols"][pid] = {
            "status": proto.status,
            "ctd": proto.ctd,
            "opt_in": proto.opt_in,
            "blocked_reasons": list(proto.blocked_reasons),
            "stages": stages,
        }
    if as_json:
        _emit_json(out)
        return
    click.echo(
        f"registry {reg.sha256[:16]}...; evidence sets: {', '.join(store.names) or '(none)'}"
    )
    for pid, p in out["protocols"].items():
        color = "red" if p["status"] == "blocked" else "green"
        click.echo(f"\n{pid} -> {p['ctd']}  [" + click.style(p["status"], fg=color) + "]")
        for r in p["blocked_reasons"]:
            click.echo(f"  blocked: {r}")
        for sid, st in p["stages"].items():
            ready = [e for e, c in st["coverage"].items() if c["ready"]]
            missing = [e for e, c in st["coverage"].items() if not c["ready"]]
            ecps = {e: c["ecp_ncore"] for e, c in st["coverage"].items() if c["ecp_ncore"]}
            click.echo(f"  {sid} ({st['resolved']}, {st['basis']})")
            click.echo(f"    evidence ready: {' '.join(ready) or '-'}")
            if missing:
                click.secho(f"    missing:        {' '.join(missing)}", fg="yellow")
            if ecps:
                click.echo(f"    ECP core electrons: {ecps}")
            lib = [e for e, c in st["coverage"].items() if c["source"] == "library"]
            if lib:
                click.echo(f"    from installed library (verified): {' '.join(lib)}")
    guesses = sorted(
        {
            f"{e} ({c['radius']} A, {c['radius_quality']})"
            for p in out["protocols"].values()
            for st in p["stages"].values()
            for e, c in st["coverage"].items()
            if c["radius_quality"] in ("some guess", "reasonable guess")
        }
    )
    if guesses:
        click.secho(
            "\nCOSMO radii that the vendor radii.cosmo marks as not optimized: "
            + ", ".join(guesses),
            fg="yellow",
        )


@turbomole.command("verify-inputs")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def turbomole_verify_inputs(app: AppContext, as_json) -> None:
    """Compare generated control files with the harvested native reference controls."""
    from dataclasses import asdict

    from pcb_leaching.turbomole.basisdata import load_store
    from pcb_leaching.turbomole.protocols import load_registry
    from pcb_leaching.turbomole.reference import verify_inputs

    store = load_store(_evidence_dir(app))  # evidence only: compare with native data
    if store.empty:
        raise PcbLeachingError("no harvested evidence; run 'pcb-leaching turbomole harvest' first")
    results = verify_inputs(store, load_registry())
    if as_json:
        _emit_json([asdict(r) for r in results])
    else:
        for r in results:
            color = {"match": "green", "declared_only": "green", "different": "red"}.get(r.status)
            click.echo(
                f"{click.style(f'{r.status:13s}', fg=color)} {r.stage:24s} "
                f"{'/'.join(r.elements) or '-':6s} q={r.charge:+d} m={r.multiplicity} {r.job}"
                + (f"  ({r.note})" if r.note else "")
            )
            for d in r.differences:
                if not d["declared"]:
                    click.echo(
                        f"      ${d['group']}: generated {d['generated']} "
                        f"vs reference {d['reference']}"
                    )
        c = Counter(r.status for r in results)
        click.echo(f"\n{dict(c)}")
    if any(r.status == "different" for r in results):
        sys.exit(EXIT_FAILED)


@turbomole.command("verify-library")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def turbomole_verify_library(app: AppContext, as_json) -> None:
    """Check the installed basis library and radii.cosmo against the harvested evidence.

    Reads $TURBODIR/basen, jbasen and the calculate driver's radii.cosmo (read only). A
    basis/auxiliary/ECP family becomes usable for elements without evidence only if every
    harvested element of that family is reproduced numerically. Writes
    <library>/turbomole/library-verification.json.
    """
    from pcb_leaching.turbomole.basisdata import load_store
    from pcb_leaching.turbomole.library import (
        TurbomoleLibrary,
        verify_library,
        write_verification,
    )

    root, radii = _turbomole_paths(app)
    if root is None or not root.is_dir():
        raise PcbLeachingError(f"TURBOMOLE root not found: {root}")
    store = load_store(_evidence_dir(app))
    if store.empty:
        raise PcbLeachingError("no harvested evidence to verify against; run 'turbomole harvest'")
    v = verify_library(TurbomoleLibrary(root, radii), store)
    write_verification(v, _verification_path(app))
    if as_json:
        _emit_json(v.to_dict())
        return
    click.echo(f"library {root}; radii {radii}")
    for key, fam in sorted(v.families.items()):
        ok = fam["verified"]
        click.echo(
            click.style("verified  " if ok else "FAILED    ", fg="green" if ok else "red")
            + f"{key:20s} matched {len(fam['matched'])}"
            + (f", mismatched {fam['mismatched']}" if fam["mismatched"] else "")
            + (f", missing {fam['missing']}" if fam["missing"] else "")
        )
    bad = {e: r for e, r in v.radii.items() if not r["match"]}
    click.echo(f"radii: {'all ' + str(len(v.radii)) + ' match' if v.radii_passed else bad}")
    click.echo(f"-> {_verification_path(app)}")
    if not v.radii_passed or any(not f["verified"] for f in v.families.values()):
        sys.exit(EXIT_FAILED)


def _print_plan(plan, as_json: bool, extra: dict | None = None) -> None:
    s = plan.summary()
    if as_json:
        _emit_json(
            {
                **s,
                **(extra or {}),
                "jobs_detail": [
                    {
                        "job_id": j.job_id,
                        "stage": j.stage.key,
                        "levels": sorted(j.levels),
                        "status": j.status,
                        "reason": j.reason,
                        "depends_on": j.depends_on,
                        "fingerprint": j.fingerprint,
                    }
                    for j in plan.jobs.values()
                ],
            }
        )
        return
    click.echo(
        f"run {s['run']}: {s['species']} species, levels {', '.join(s['levels'])}, "
        f"{s['candidates']} candidates, {s['jobs']} TURBOMOLE stage jobs"
    )
    for stage, d in s["jobs_by_stage"].items():
        click.echo(f"  {stage:28s} ready {d['ready']:4d}   blocked {d['blocked']:4d}")
    if s["blocked_job_reasons"]:
        click.secho("blocked job reasons:", fg="yellow")
        for reason, n in list(s["blocked_job_reasons"].items())[:15]:
            click.echo(f"  {n:4d}  {reason}")
    for k, v in s["blocked_species_levels"].items():
        click.secho(f"  unsupported {k}: {v}", fg="yellow")


def _missing_medium_components(cfg, lib: Library, selected: set[str]) -> tuple[dict, list]:
    """Medium constituents of the run that the species selection does not calculate."""
    from pcb_leaching.compositions.resolver import CompositionResolver, load_catalog
    from pcb_leaching.cosmotherm.planner import medium_components

    needed, notes = medium_components(cfg, CompositionResolver(load_catalog(), lib))
    return {s: m for s, m in needed.items() if s not in selected}, notes


def _estimate_sources(app: AppContext, run: str, sources: tuple[str, ...]) -> list[Path]:
    """Manifests whose measured attempts feed the estimate: the named runs, or by default
    every other run of the project that has a manifest."""
    if sources:
        return [_run_dir(app, s) / "manifest.sqlite" for s in sources if s]
    runs_root = _run_dir(app, run).parent
    if not runs_root.is_dir():
        return []
    return sorted(
        d / "manifest.sqlite"
        for d in runs_root.iterdir()
        if d.is_dir() and d.name != run and (d / "manifest.sqlite").is_file()
    )


def _plan_estimate(app: AppContext, lib: Library, plan, manifest: list[Path]):
    from pcb_leaching.turbomole.estimate import estimate

    by_stage: dict[str, list[tuple[str, str]]] = {}
    for j in plan.jobs.values():
        by_stage.setdefault(j.stage.key, []).append((j.species_id, j.candidate_id))
    return [estimate(lib, pairs, stage, manifest) for stage, pairs in sorted(by_stage.items())]


def _print_estimates(estimates, workers: int) -> None:
    from pcb_leaching.turbomole.estimate import format_duration as fd

    for e in estimates:
        t = e.totals()
        click.echo(f"\ncost estimate {e.stage} from measured attempts in:")
        for src in e.source.split(", "):
            click.echo(f"  {src}")
        if not any(c.observations for c in e.classes.values()):
            click.echo("  no measured attempts for this stage; no estimate")
            continue
        click.echo(
            f"  {'class':24s} {'plan':>5s} {'pilot ok/fail':>13s} "
            f"{'min':>8s} {'median':>8s} {'max':>8s}  note"
        )
        for c in sorted(e.classes.values(), key=lambda c: (-c.planned, c.cost_class)):
            if not c.planned:
                continue
            st = c.stats()
            note = ""
            if c.failed:
                spent = fd(sum(o.total_s for o in c.failed))
                note = f"{len(c.failed)} pilot job(s) never completed ({spent})"
            cols = (
                f"{fd(st['min_s']):>8s} {fd(st['median_s']):>8s} {fd(st['max_s']):>8s}"
                if st
                else f"{'-':>8s} {'-':>8s} {'-':>8s}"
            )
            if not st and not note:
                note = f"no pilot data; proxy {c.proxy}" if c.proxy else "no pilot data"
            click.echo(
                f"  {c.cost_class:24s} {c.planned:5d} "
                f"{len(c.completed):>6d}/{len(c.failed):<6d} {cols}  {note}"
            )
        click.echo(
            f"  measured classes, {t['estimated_candidates']}/{t['planned_candidates']} "
            "candidates: "
            f"median {fd(t['median_s'])}, upper {fd(t['max_s'])} (one job at a time); "
            f"with retries as in the pilot {fd(t['all_attempts_s'])}"
        )
        if workers > 1:
            click.echo(
                f"  with {workers} workers: about {fd(t['median_s'] / workers)} to "
                f"{fd(t['max_s'] / workers)} wall time if jobs do not compete for cores"
            )
        if t["proxy_candidates"]:
            click.echo(
                f"  {t['proxy_candidates']} candidate(s) without pilot data, by proxy class "
                f"(nearest atom count): median {fd(t['proxy_median_s'])}, "
                f"upper {fd(t['proxy_max_s'])}"
            )
        if t["no_estimate_candidates"]:
            click.secho(
                f"  {t['no_estimate_candidates']} candidate(s) not estimated (pilot jobs of the "
                "class never completed): " + ", ".join(t["no_estimate_classes"]),
                fg="yellow",
            )
        if e.already_completed:
            click.echo(
                f"  {len(e.already_completed)} candidate(s) already completed in a source run "
                "(not reused across runs; they are recalculated)"
            )


@turbomole.command("plan")
@click.argument("run")
@filters
@click.option("--json", "as_json", is_flag=True)
@click.option("--strict", is_flag=True, help="Exit nonzero if any job is blocked.")
@click.option(
    "--estimate-from",
    multiple=True,
    help="Run(s) whose measured attempts give the cost estimate (repeatable; default: every "
    "other run with a manifest; '' to skip).",
)
@click.pass_obj
@_run_safely
def turbomole_plan(
    app: AppContext, run, level, species, collection, as_json, strict, estimate_from
) -> None:
    """Plan candidate x stage jobs for RUN (dry; writes nothing, runs nothing).

    Also checks that every constituent of the run's media is in the species selection, and
    estimates the cost from the measured attempts of an earlier run (default: pilot).
    """
    cfg, lib, _reg, plan = _build_plan(app, run, level, species, collection)
    selected = {j.species_id for j in plan.jobs.values()} | {s for s, _ in plan.blocked_species}
    missing, notes = ({}, [])
    if not (species or collection):
        missing, notes = _missing_medium_components(cfg, lib, selected)
    skip = estimate_from == ("",)
    sources = [] if skip else _estimate_sources(app, run, estimate_from)
    estimates = _plan_estimate(app, lib, plan, sources) if sources else []
    if as_json:
        _print_plan(
            plan,
            True,
            extra={
                "missing_medium_components": missing,
                "unresolved_media": notes,
                "cost_estimates": [e.to_dict() for e in estimates],
            },
        )
    else:
        _print_plan(plan, False)
        if missing:
            click.secho(
                "medium constituents not in the run's species selection (their media will be "
                "blocked):",
                fg="red",
            )
            for sid, media in missing.items():
                click.echo(f"  {sid:8s} needed by {', '.join(media)}")
        for n in notes:
            click.secho(f"  unresolved medium: {n}", fg="yellow")
        workers = cfg.execution.workers or 1
        _print_estimates(estimates, workers)
    if strict and (
        missing or plan.blocked_species or any(j.status == "blocked" for j in plan.jobs.values())
    ):
        sys.exit(EXIT_FAILED)


@turbomole.command("prepare")
@click.argument("run")
@filters
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def turbomole_prepare(app: AppContext, run, level, species, collection, as_json) -> None:
    """Write native inputs for RUN and register the jobs in the run manifest."""
    from pcb_leaching.turbomole.pipeline import prepare

    cfg, _lib, _reg, plan = _build_plan(app, run, level, species, collection)
    run_dir = _run_dir(app, cfg.name)
    with Manifest(run_dir / "manifest.sqlite") as m:
        counts = prepare(plan, run_dir, m)
    if as_json:
        _emit_json({"run_dir": str(run_dir), **counts, **plan.summary()})
        return
    _print_plan(plan, False)
    click.echo(
        f"\nprepared in {run_dir / 'turbomole' / 'jobs'}: {counts['ready']} ready, "
        f"{counts['unchanged']} already completed with identical inputs, "
        f"{counts['outdated']} outdated, {counts['blocked']} blocked"
    )


@turbomole.command("run")
@click.argument("run")
@filters
@click.option("--workers", type=click.IntRange(min=1), help="Parallel jobs (default: config).")
@click.option(
    "--cpus-per-job",
    type=click.IntRange(min=1),
    help="Only 1 is supported: the reference build is not OMP-parallel.",
)
@click.option("--timeout-minutes", type=click.FloatRange(min=0, min_open=True))
@click.option(
    "--retry-failed",
    is_flag=True,
    help="Also rerun jobs that failed in an earlier run (bounded by --max-attempts).",
)
@click.option(
    "--auto-retry/--no-auto-retry",
    default=True,
    show_default=True,
    help="Retry SCF and geometry-convergence failures within this run (SCF rescue ladder; "
    "optimizations continue from their last geometry).",
)
@click.option(
    "--max-attempts",
    type=click.IntRange(min=1),
    default=3,
    show_default=True,
    help="Attempts per job; interrupted attempts do not count.",
)
@click.option("--force", is_flag=True, help="Rerun completed jobs too (never bypasses checks).")
@click.option("--job", "job_ids", multiple=True, help="Only these job IDs.")
@click.option("--sysname", help="TURBOMOLE binary subdirectory (default: config or sysname).")
@click.option("--dry-run", is_flag=True, help="List the jobs that would run; start nothing.")
@click.option("--progress/--no-progress", default=None)
@click.pass_obj
@_run_safely
def turbomole_run(
    app: AppContext,
    run,
    level,
    species,
    collection,
    workers,
    cpus_per_job,
    timeout_minutes,
    retry_failed,
    auto_retry,
    max_attempts,
    force,
    job_ids,
    sysname,
    dry_run,
    progress,
) -> None:
    """Execute prepared TURBOMOLE jobs for RUN and validate every attempt.

    Starts licensed TURBOMOLE programs. Run 'turbomole prepare RUN' first.
    """
    from pcb_leaching.turbomole.environment import resolve_environment
    from pcb_leaching.turbomole.pipeline import RunOptions, is_run_candidate, run_jobs

    cfg, _lib, reg, plan = _build_plan(app, run, level, species, collection)
    pc = app.project.config
    if (cpus_per_job or cfg.execution.cpus_per_job or pc.execution.cpus_per_job) != 1:
        raise ConfigError(
            "cpus_per_job must be 1: the reference TURBOMOLE build is not OMP-parallel"
        )
    run_dir = _run_dir(app, cfg.name)
    mpath = run_dir / "manifest.sqlite"
    if not mpath.is_file():
        raise PcbLeachingError(f"no manifest for run {cfg.name!r}; run 'turbomole prepare' first")
    selected = set(plan.jobs)
    if job_ids:
        unknown = sorted(set(job_ids) - selected)
        if unknown:
            raise ConfigError(f"unknown job id(s) for this selection: {unknown}")
        selected = set(job_ids)
    opts = RunOptions(
        workers=workers or cfg.execution.workers or pc.execution.workers,
        timeout_s=60
        * (timeout_minutes or cfg.execution.timeout_minutes or pc.execution.timeout_minutes or 0)
        or None,
        retry_failed=retry_failed,
        auto_retry=auto_retry,
        force=force,
        max_attempts=max_attempts,
        only=selected,
        scf_rescue=tuple(r.model_dump() for r in reg.registry.common.scf_rescue),
    )
    with Manifest(mpath) as m:
        stale_fp = [
            j.job_id
            for j in m.jobs("turbomole")
            if j.job_id in plan.jobs and j.fingerprint != plan.jobs[j.job_id].fingerprint
        ]
        if stale_fp:
            raise PcbLeachingError(
                f"{len(stale_fp)} job(s) have inputs that differ from the current plan "
                f"(e.g. {stale_fp[0]}); run 'turbomole prepare {run}' again."
            )
        candidates = [
            j for j in m.jobs("turbomole") if j.job_id in selected and is_run_candidate(j, opts)
        ]
        if dry_run:
            for j in candidates:
                click.echo(f"would run {j.job_id} [{j.status}]")
            click.echo(
                f"{len(candidates)} job(s) would run (dependencies permitting); nothing started."
            )
            return
        if not candidates:
            click.echo("nothing to run")
            return
        sw = resolve_software(pc, run=cfg, system=current_platform().system)
        tm_sysname = sysname or (cfg.software.turbomole.sysname if cfg.software else None)
        tm_sysname = tm_sysname or pc.software.turbomole.sysname
        env = resolve_environment(sw["turbomole_root"].value, sysname=tm_sysname)
        click.echo(
            f"TURBOMOLE binaries: {env.turbodir / 'bin' / env.sysname} ({env.sysname_source})"
        )
        show = (
            progress
            if progress is not None
            else (
                cfg.execution.progress
                if cfg.execution.progress is not None
                else pc.execution.progress
            )
        )
        bar = None
        if show:
            from tqdm import tqdm

            bar = tqdm(total=len(candidates), unit="job", desc="turbomole")

        def report(jid: str, status: str) -> None:
            if status in ("running", "recovered"):
                return
            if status == "retrying":
                if bar is not None:
                    bar.total += 1
                    bar.refresh()
                else:
                    click.echo(f"{status:15s} {jid}")
                return
            if bar is not None:
                bar.update(1)
                bar.set_postfix_str(f"{status}: {jid[:40]}")
            else:
                click.echo(f"{status:15s} {jid}")

        try:
            counts = run_jobs(
                run_dir=run_dir,
                manifest=m,
                env=env,
                structures_dir=_structures_dir(app),
                opts=opts,
                progress=report,
            )
        except KeyboardInterrupt:
            if bar is not None:
                bar.close()
            click.secho(
                "interrupted; running attempts were stopped and recorded", fg="red", err=True
            )
            sys.exit(EXIT_INTERRUPTED)
        if bar is not None:
            bar.close()
    click.echo(f"finished: {counts}")
    if any(k in counts for k in ("failed", "invalid_output", "interrupted")):
        click.echo(f"details: pcb-leaching status {run}")
        sys.exit(EXIT_FAILED)


@turbomole.command("collect")
@click.argument("run")
@filters
@click.option("--dry-run", is_flag=True, help="Show the selection; publish nothing.")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def turbomole_collect(app: AppContext, run, level, species, collection, dry_run, as_json) -> None:
    """Select the lowest-energy valid candidate per species and level and publish it."""
    from dataclasses import asdict

    from pcb_leaching.turbomole.pipeline import collect

    cfg, lib, reg, plan = _build_plan(app, run, level, species, collection)
    run_dir = _run_dir(app, cfg.name)
    mpath = run_dir / "manifest.sqlite"
    if not mpath.is_file():
        raise PcbLeachingError(f"no manifest for run {cfg.name!r}")
    with Manifest(mpath) as m:
        sel = collect(
            plan=plan,
            run_dir=run_dir,
            run_name=cfg.name,
            manifest=m,
            lib=lib,
            library_dir=_library_dir(app),
            registry=reg,
            dry_run=dry_run,
        )
    if as_json:
        _emit_json([asdict(s) for s in sel])
        return
    for s in sel:
        color = {
            "published": "green",
            "unchanged": "green",
            "invalid": "red",
            "withdrawn": "red",
        }.get(s.status, "yellow")
        line = f"{s.level:14s} {s.species_id:18s} " + click.style(f"{s.status:15s}", fg=color)
        if s.selected:
            line += f" {s.selected}"
            if len(s.alternatives) > 1:
                line += (
                    "  ("
                    + ", ".join(
                        f"{a['candidate_id']} +{a['relative_kj_mol']:.1f}"
                        for a in s.alternatives[1:]
                    )
                    + " kJ/mol)"
                )
        elif s.reason:
            line += f" {s.reason[:110]}"
        click.echo(line)
    if dry_run:
        click.echo("dry run: nothing published or withdrawn")
    click.echo("Published files are 'unverified' until COSMOtherm qualification (Milestone 2).")


@cli.command("status")
@click.argument("run")
@click.option("--json", "as_json", is_flag=True)
@click.option("--all", "show_all", is_flag=True, help="List every job, not only problems.")
@click.pass_obj
@_run_safely
def status_cmd(app: AppContext, run, as_json, show_all) -> None:
    """Job counts, failures and progress of RUN for every backend."""
    cfg = load_run_config(run_config_path(app.project.root, run))
    mpath = _run_dir(app, cfg.name) / "manifest.sqlite"
    if not mpath.is_file():
        raise PcbLeachingError(f"no manifest for run {cfg.name!r} (nothing prepared yet)")
    with Manifest(mpath) as m:
        jobs = m.jobs()
        if as_json:
            _emit_json(
                [
                    {
                        "job_id": j.job_id,
                        "backend": j.backend,
                        "status": j.status,
                        "reason": j.reason,
                        "attempts": j.attempts,
                        "levels": j.levels,
                        "warnings": j.result.get("warnings", []),
                    }
                    for j in jobs
                ]
            )
            return
        by_backend: dict[str, Counter] = {}
        for j in jobs:
            by_backend.setdefault(j.backend, Counter())[j.status] += 1
        for b, c in by_backend.items():
            click.echo(f"{b}: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())))
        for j in jobs:
            if show_all or j.status in (
                "failed",
                "invalid_output",
                "interrupted",
                "blocked",
                "outdated",
            ):
                click.echo(f"  {j.status:15s} {j.job_id}  {j.reason[:120]}")
            for w in j.result.get("warnings", []) if j.status == "completed" else []:
                click.secho(f"  warning         {j.job_id}  {w}", fg="yellow")
