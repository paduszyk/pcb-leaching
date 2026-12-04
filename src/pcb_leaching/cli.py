"""Command-line interface.

Only implemented commands are registered. TURBOMOLE commands live in
:mod:`pcb_leaching.cli_turbomole`; only ``turbomole run`` starts a licensed program.
"""

from __future__ import annotations

import functools
import json
import logging
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import click

from pcb_leaching import __version__
from pcb_leaching.chemistry import electron_count, molar_mass, multiplicity_parity_ok
from pcb_leaching.compositions.resolver import (
    DEFAULT_BASIS,
    DRY_BASIS,
    CompositionResolver,
    load_catalog,
)
from pcb_leaching.config import (
    ENV_SOFTWARE,
    LoadedProjectConfig,
    load_project_config,
    load_run_config,
    resolve_software,
    run_config_path,
)
from pcb_leaching.errors import PcbLeachingError
from pcb_leaching.library.loader import Library, load_library
from pcb_leaching.library.validation import Issue, validate_species
from pcb_leaching.platform import current_platform
from pcb_leaching.provenance import builtin_definition_hashes, combined_hash
from pcb_leaching.thermodynamics.definitions import validate_reactions, validate_salts

log = logging.getLogger("pcb_leaching")

EXIT_OK = 0
EXIT_FAILED = 1  # validation errors or blocked gate (with --strict)
EXIT_USAGE = 2  # Click usage errors


@dataclass
class AppContext:
    config_path: Path | None
    project_root: Path | None
    _loaded: LoadedProjectConfig | None = None

    @property
    def project(self) -> LoadedProjectConfig:
        if self._loaded is None:
            self._loaded = load_project_config(
                config_path=self.config_path, project_root=self.project_root
            )
        return self._loaded


def _emit_json(data: object) -> None:
    click.echo(json.dumps(data, indent=2, sort_keys=False, default=str))


def _run_safely(fn):
    """Convert expected errors into a clean message and nonzero exit."""

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except PcbLeachingError as exc:
            click.secho(f"error: {exc}", fg="red", err=True)
            sys.exit(EXIT_FAILED)

    return wrapper


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(__version__, prog_name="pcb-leaching")
@click.option(
    "--config",
    "config_path",
    type=click.Path(path_type=Path, dir_okay=False),
    help="Project/machine configuration file (default: <project-root>/config.yaml).",
)
@click.option(
    "--project-root",
    type=click.Path(path_type=Path, file_okay=False),
    help="Project directory (default: discovered from the current directory).",
)
@click.option("-v", "--verbose", count=True, help="Increase log verbosity.")
@click.pass_context
def cli(
    ctx: click.Context, config_path: Path | None, project_root: Path | None, verbose: int
) -> None:
    """TURBOMOLE/COSMOtherm screening of deep eutectic solvents for PCB metal leaching."""
    logging.basicConfig(
        level=logging.WARNING - 10 * min(verbose, 2), format="%(levelname)s %(name)s: %(message)s"
    )
    ctx.obj = AppContext(config_path, project_root)


# --- doctor ------------------------------------------------------------------------------------


@cli.command()
@click.option("--turbodir", type=click.Path(path_type=Path), help="Override TURBOMOLE root.")
@click.option(
    "--calculate", type=click.Path(path_type=Path), help="Override TURBOMOLE calculate driver."
)
@click.option(
    "--cosmotherm", type=click.Path(path_type=Path), help="Override COSMOtherm executable."
)
@click.option(
    "--ctdata", type=click.Path(path_type=Path), help="Override COSMOtherm parameter directory."
)
@click.option(
    "--license-dir", type=click.Path(path_type=Path), help="Override COSMOtherm license directory."
)
@click.option("--json", "as_json", is_flag=True, help="Print the full report as JSON.")
@click.option(
    "--output",
    type=click.Path(path_type=Path, dir_okay=False),
    help="Also write the JSON report here.",
)
@click.option("--strict", is_flag=True, help="Exit nonzero if any check is blocked.")
@click.pass_obj
@_run_safely
def doctor(
    app: AppContext, turbodir, calculate, cosmotherm, ctdata, license_dir, as_json, output, strict
) -> None:
    """Diagnose installation paths and environment (static; runs no licensed program)."""
    from pcb_leaching.doctor import run_doctor

    info = current_platform()
    overrides = {
        "turbomole_root": turbodir,
        "turbomole_calculate": calculate,
        "cosmotherm_executable": cosmotherm,
        "cosmotherm_parameter_directory": ctdata,
        "cosmotherm_license_directory": license_dir,
    }
    paths = resolve_software(app.project.config, overrides=overrides, system=info.system)
    report = run_doctor(paths, info)
    data = report.to_dict()
    data["project"] = {
        "root": str(app.project.root),
        "config": str(app.project.path) if app.project.path else None,
    }
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(data, indent=2, default=str) + "\n", encoding="utf-8")
    if as_json:
        _emit_json(data)
    else:
        click.echo(f"Project root: {app.project.root}")
        click.echo(f"Project config: {app.project.path or '(none; built-in defaults)'}")
        click.echo("Resolved software paths:")
        for key, val in paths.items():
            click.echo(f"  {key:32s} {val.value or '-'}  [{val.source}; env {ENV_SOFTWARE[key]}]")
        colors = {"ok": "green", "info": None, "warning": "yellow", "blocked": "red"}
        group = None
        for c in report.checks:
            if c.group != group:
                group = c.group
                click.echo(f"\n{group}")
            click.echo(
                f"  {click.style(f'{c.status:8s}', fg=colors[c.status])} {c.name}: {c.detail}"
            )
            if c.remediation and c.status in ("warning", "blocked"):
                click.echo(f"           -> {c.remediation}")
        if report.documentation:
            click.echo("\ndocumentation candidates:")
            for p in report.documentation[:15]:
                click.echo(f"  {p}")
            if len(report.documentation) > 15:
                click.echo(f"  ... {len(report.documentation) - 15} more (see --json)")
        click.echo("\ngate:")
        for k, v in report.gate.items():
            click.echo(f"  {k}: {v}")
    if strict and report.blocked:
        sys.exit(EXIT_FAILED)


# --- config ------------------------------------------------------------------------------------


@cli.group()
def config() -> None:
    """Inspect resolved configuration."""


@config.command("show")
@click.argument("run", required=False)
@click.pass_obj
@_run_safely
def config_show(app: AppContext, run: str | None) -> None:
    """Show the resolved project configuration (and validate RUN, if given)."""
    loaded = app.project
    run_cfg = load_run_config(run_config_path(loaded.root, run)) if run else None
    info = current_platform()
    paths = resolve_software(loaded.config, run=run_cfg, system=info.system)
    data = {
        "project_root": str(loaded.root),
        "project_config": str(loaded.path) if loaded.path else None,
        "project": loaded.config.model_dump(mode="json"),
        "software_resolved": {
            k: {"value": str(v.value) if v.value else None, "source": v.source}
            for k, v in paths.items()
        },
    }
    if run_cfg is not None:
        lib = load_library()
        unknown = [c for c in run_cfg.species.collections if c not in lib.collections]
        unknown += [s for s in run_cfg.species.ids if s not in lib.species]
        catalog = load_catalog()
        unknown += [
            f for f in (run_cfg.solvents.formulations or []) if f not in catalog.formulations
        ]
        if unknown:
            raise PcbLeachingError(
                f"Run {run_cfg.name!r} references unknown definitions: {unknown}"
            )
        data["run"] = run_cfg.model_dump(mode="json")
    _emit_json(data)


# --- library -----------------------------------------------------------------------------------


@cli.group()
def library() -> None:
    """Curated species library: collections, validation and inspection."""


def _all_issues(lib: Library) -> list[Issue]:
    return validate_species(lib) + validate_salts(lib) + validate_reactions(lib)


@library.command("validate")
@click.option("--json", "as_json", is_flag=True)
@click.option("--show-warnings/--hide-warnings", default=True)
@_run_safely
def library_validate(as_json: bool, show_warnings: bool) -> None:
    """Validate species, salt and reaction definitions (static checks only)."""
    lib = load_library()
    issues = _all_issues(lib)
    errors = [i for i in issues if i.severity == "error"]
    hashes = builtin_definition_hashes()
    by_sel = Counter(s.selection for s in lib.species.values())
    metal = [s for s in lib.species.values() if s.metal]
    summary = {
        "species": len(lib.species),
        "species_by_selection": dict(by_sel),
        "metal_species_default": sum(1 for s in metal if s.selection == "default"),
        "metal_species_optional": sum(1 for s in metal if s.selection == "optional"),
        "bare_metal_ions": len(lib.in_collection("bare_metal_ions")),
        "salts": len(lib.salts),
        "reactions": len(lib.reactions),
        "errors": len(errors),
        "warnings": len(issues) - len(errors),
        "definitions_fingerprint": combined_hash(hashes),
        "definition_hashes": hashes,
        "scope_note": (
            "Static definition checks only; no protocol compatibility or COSMO readiness "
            "is implied."
        ),
    }
    if as_json:
        _emit_json({"summary": summary, "issues": [vars(i) for i in issues]})
    else:
        for k in (
            "species",
            "metal_species_default",
            "metal_species_optional",
            "bare_metal_ions",
            "salts",
            "reactions",
        ):
            click.echo(f"{k:24s} {summary[k]}")
        click.echo(f"{'definitions fingerprint':24s} {summary['definitions_fingerprint'][:16]}...")
        for i in issues:
            if i.severity == "error" or show_warnings:
                click.secho(str(i), fg="red" if i.severity == "error" else "yellow")
        click.secho(
            f"{len(errors)} error(s), {summary['warnings']} warning(s)",
            fg="red" if errors else "green",
        )
        click.echo(summary["scope_note"])
    if errors:
        sys.exit(EXIT_FAILED)


def _readiness_label(published: dict[str, dict[str, dict]], members) -> str:
    if not members:
        return "-"
    parts = []
    for level, entries in sorted(published.items()):
        n = sum(1 for s in members if entries.get(s.id, {}).get("readiness") == "unverified")
        if n:
            parts.append(f"{level} unverified {n}/{len(members)}")
    return "; ".join(parts) or "not_calculated"


@library.command("collections")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def library_collections(app: AppContext, as_json: bool) -> None:
    """List collections with species counts, default role and COSMO readiness."""
    from pcb_leaching.turbomole.pipeline import library_readiness

    lib = load_library()
    published = library_readiness(app.project.project_path("library"))
    rows = []
    for c in lib.collections.values():
        members = lib.in_collection(c.id)
        rows.append(
            {
                "collection": c.id,
                "role": c.default_role,
                "default_enabled": c.default_enabled,
                "species": len(members),
                "cosmo_readiness": _readiness_label(published, members),
            }
        )
    if as_json:
        _emit_json(rows)
        return
    click.echo(f"{'collection':34s} {'role':10s} {'default':8s} {'species':>7s}  readiness")
    for r in rows:
        click.echo(
            f"{r['collection']:34s} {r['role']:10s} {str(r['default_enabled']):8s} "
            f"{r['species']:7d}  {r['cosmo_readiness']}"
        )
    click.echo(
        "'unverified' = published TURBOMOLE COSMO file that passed static validation; "
        "COSMOtherm qualification (Milestone 2) is still required."
    )


@library.command("inspect")
@click.argument("species_id")
@click.option("--json", "as_json", is_flag=True)
@click.pass_obj
@_run_safely
def library_inspect(app: AppContext, species_id: str, as_json: bool) -> None:
    """Show the definition, derived checks, seeds and COSMO readiness for one species."""
    import json as _json

    from pcb_leaching.turbomole.pipeline import library_readiness

    lib = load_library()
    sp = lib.species.get(species_id)
    if sp is None:
        raise PcbLeachingError(f"Unknown species {species_id!r}")
    n_el = electron_count(sp.elements, sp.charge)
    data = sp.model_dump(mode="json")
    data["derived"] = {
        "molar_mass_g_mol": round(molar_mass(sp.elements), 6),
        "all_electron_count": n_el,
        "multiplicity_parity": {m: multiplicity_parity_ok(n_el, m) for m in sp.multiplicities},
        "salts": sorted(s.salt_id for s in lib.salts.values() if species_id in s.components),
        "reactions": sorted(
            r.reaction_id for r in lib.reactions.values() if species_id in r.signed()
        ),
        "issues": [str(i) for i in validate_species(lib) if i.subject == species_id],
    }
    library_dir = app.project.project_path("library")
    manifest = library_dir / "structures" / "generated" / "manifest.json"
    seeds: list[str] | str = "not built (run 'pcb-leaching library build')"
    if manifest.is_file():
        mdata = _json.loads(manifest.read_text(encoding="utf-8"))
        if species_id in mdata.get("species", {}):
            seeds = [c["candidate_id"] for c in mdata["species"][species_id]]
        elif species_id in mdata.get("blocked", {}):
            seeds = "blocked: " + mdata["blocked"][species_id]
    data["derived"]["candidates"] = seeds
    published = library_readiness(library_dir)
    data["derived"]["cosmo_readiness"] = {
        level: (
            f"{e[species_id]['readiness']} ({e[species_id]['candidate_id']}, "
            f"{e[species_id]['cosmo_file']})"
        )
        for level, e in published.items()
        if species_id in e
    } or "not_calculated"
    if as_json:
        _emit_json(data)
        return
    for k, v in data.items():
        if k != "derived":
            click.echo(f"{k:22s} {v}")
    click.echo("derived:")
    for k, v in data["derived"].items():
        if isinstance(v, list) and len(v) > 8:
            v = ", ".join(v[:8]) + f", ... ({len(v)} total)"
        click.echo(f"  {k:20s} {v}")


# --- compositions ------------------------------------------------------------------------------


@cli.group()
def compositions() -> None:
    """Built-in solvent formulations and composition resolution."""


@compositions.command("validate")
@click.option("--formulation", "formulations", multiple=True, help="Restrict to formulation ID(s).")
@click.option(
    "--scenario",
    "scenarios",
    multiple=True,
    metavar="FORMULATION=SCENARIO",
    help="Select a composition hypothesis, e.g. s03_mal_gly_naoh=neutralization_zwitterion.",
)
@click.option("--json", "as_json", is_flag=True)
@_run_safely
def compositions_validate(
    formulations: tuple[str, ...], scenarios: tuple[str, ...], as_json: bool
) -> None:
    """Resolve the built-in recipes under the confirmed mass basis and report assumptions."""
    lib = load_library()
    catalog = load_catalog()
    resolver = CompositionResolver(catalog, lib)
    chosen: dict[str, str] = {}
    for item in scenarios:
        fid, sep, name = item.partition("=")
        if not sep:
            raise click.BadParameter(
                f"expected FORMULATION=SCENARIO, got {item!r}", param_hint="--scenario"
            )
        chosen[fid] = name
    ids = list(formulations) or list(catalog.formulations)
    results = []
    for fid in ids:
        results.append(resolver.resolve(fid, scenario=chosen.get(fid), basis=DEFAULT_BASIS))
        results.append(resolver.resolve(fid, basis=DRY_BASIS))
    if as_json:
        _emit_json([r.model_dump(mode="json") for r in results])
        return
    for r in results:
        head = f"{r.formulation_id} [{r.basis}]" + (f" scenario={r.scenario}" if r.scenario else "")
        color = {"blocked": "red", "provisional": "yellow"}.get(r.status, "green")
        click.echo(f"\n{head}: " + click.style(r.status, fg=color) + f"  T = {r.temperature_k} K")
        if r.blocked_reason:
            click.echo(f"  blocked: {r.blocked_reason}")
        for sid, x in r.mole_fractions.items():
            click.echo(f"  x({sid:6s}) = {x:.6f}   n = {r.amounts_mol[sid]:.6f} mol")
        if r.total_mass_g is not None and r.basis == DEFAULT_BASIS:
            click.echo(
                f"  mass balance {r.total_mass_g:.9f} g; net charge {r.net_charge_mol:+.2e} mol; "
                f"implied total water {r.implied_total_water_wt_percent:.3f} wt%"
            )
        for w in r.warnings:
            click.secho(f"  warning: {w}", fg="yellow")
    click.echo(
        "\nCompositions are preparation amounts on the confirmed 100 g total-mass basis "
        "(S03 acid/base scenarios remain hypotheses), not measured or equilibrium speciation."
    )


# TURBOMOLE, structure and status commands register themselves on the groups above.
from pcb_leaching import (  # noqa: E402
    cli_cosmors,  # noqa: F401
    cli_turbomole,  # noqa: F401
)


def main() -> None:  # pragma: no cover - console entry point helper
    # Import through the package so that ``python -m pcb_leaching.cli`` sees the same group
    # object on which pcb_leaching.cli_turbomole registered its commands.
    from pcb_leaching.cli import cli as registered

    registered()


if __name__ == "__main__":  # pragma: no cover
    main()
