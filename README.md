# PCB Leaching

Computational screening of choline chloride–organic acid deep eutectic solvents (DESs) for
metal leaching from printed circuit boards. COSMO files come from **TURBOMOLE** only, and
COSMO-RS thermodynamics come from **BIOVIA COSMOtherm 2026**. COSMOconf is not used.

> **Status: Milestone 0 (bootstrap and definition audit).** The package, CLI skeleton,
> configuration, curated definitions, static validation and installation diagnostics are
> implemented and tested. No quantum-chemical or COSMOtherm job has been run, and all native
> protocols are **unverified**. See [`docs/development-notes.md`](docs/development-notes.md).

## What is implemented

| Command | Purpose |
|---|---|
| `pcb-leaching doctor` | Static diagnosis of OS, Python, uv, TURBOMOLE and COSMOtherm paths, CTD files (SHA-256), license directory (existence only) and manuals. It runs no licensed program. |
| `pcb-leaching config show [RUN]` | Resolved configuration with the source of every software path, plus validation of a run config. |
| `pcb-leaching library validate` | Checks all 126 species, 107 salts and 138 reactions: composition vs. identifier, charge, electron parity per multiplicity, coordination number, electroneutrality and element/charge balance. |
| `pcb-leaching library collections` | Collections, roles and species counts. |
| `pcb-leaching library inspect ID` | One species with its derived checks, salts and reactions. |
| `pcb-leaching compositions validate` | Resolves the four built-in formulations under the provisional 100 g basis and the dry counterfactual, and reports the assumptions. |

Planning, input generation, native execution, extraction and reporting commands arrive in
Milestones 1–3. Commands are added only when they work.

## Installation (macOS, development)

```bash
brew install uv            # or the official installer
cd "$HOME/Projects/pcb-leaching"
uv python install 3.12
uv lock                    # first time only: creates uv.lock (requires network); then commit it
uv sync --locked
uv run pcb-leaching --help
```

Copy `config.example.yaml` to `config.yaml`, which Git ignores, and adjust the paths. Then run:

```bash
uv run pcb-leaching doctor
uv run pcb-leaching doctor --json --output docs/diagnostics/doctor-$(hostname -s).json
uv run pcb-leaching library validate
uv run pcb-leaching compositions validate \
    --scenario s03_mal_gly_naoh=neutralization_zwitterion
```

For quality checks:

```bash
uv run --locked ruff check .
uv run --locked ruff format --check .
uv run --locked pytest -m 'not integration and not slow'
uv run --locked pytest --cov=pcb_leaching --cov-report=term-missing
uv build
```

Integration tests are opt-in (`pytest --run-integration`) even when licensed binaries are
present. Skipped integration tests count as unverified, not passed.

## Repository layout

```text
src/pcb_leaching/
  cli.py, config.py, platform.py, doctor.py, chemistry.py, provenance.py, errors.py
  definitions/        built-in curated tables (package data; see its README)
  library/            species models, loader, static validation
  compositions/       formulation catalog and composition resolver
  thermodynamics/     salt and reaction definition checks
configs/              run configurations (pilot, initial-screening)
tools/                development tool that transcribed the spec tables
tests/unit/           deterministic tests; no proprietary software needed
docs/                 installation, methodology, protocols, development notes
```

## Scientific scope (short)

Affinity descriptors are computed for **predefined** metal species at infinite dilution, with
a preference for electroneutral salt and transfer descriptors. They are not predictions of
equilibrium speciation, oxidative dissolution or leaching percentages. Every complex,
spin state, salt pairing and S03 acid/base scenario is a modeling hypothesis. See
[`docs/methodology.md`](docs/methodology.md).
