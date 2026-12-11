# PCB Leaching

Computational screening of choline chloride–organic acid deep eutectic solvents (DESs) for
metal leaching from printed circuit boards. COSMO files come from **TURBOMOLE** only, and
COSMO-RS thermodynamics come from **BIOVIA COSMOtherm 2026**. COSMOconf is not used.

> **Status: Milestone 2 gate passed (2026-12-04) for BP_TZVP.** 14 pilot COSMO files are
> validated against the native COSMOtherm 2026 evidence: solvent components with full scope,
> Cu/Ag/Sn species for relative same-species screening only. BP_TZVPD_FINE does not reproduce
> the COSMObase reference and stays unqualified; BP_SVP_AM1 is blocked. All pilot results are
> diagnostic. See [`docs/development-notes.md`](docs/development-notes.md) and
> [`docs/calculation-protocols.md`](docs/calculation-protocols.md).

## What is implemented

| Command | Purpose |
|---|---|
| `pcb-leaching doctor` | Static diagnosis of OS, Python, uv, TURBOMOLE and COSMOtherm paths, CTD files (SHA-256), license directory (existence only) and manuals. It runs no licensed program. |
| `pcb-leaching config show [RUN]` | Resolved configuration with the source of every software path, plus validation of a run config. |
| `pcb-leaching library validate` | Checks all 126 species, 107 salts and 138 reactions: composition vs. identifier, charge, electron parity per multiplicity, coordination number, electroneutrality and element/charge balance. |
| `pcb-leaching library collections` | Collections, roles and species counts. |
| `pcb-leaching library inspect ID` | One species with its derived checks, salts and reactions. |
| `pcb-leaching compositions validate` | Resolves the four built-in formulations under the provisional 100 g basis and the dry counterfactual, and reports the assumptions. |
| `pcb-leaching library build` | Reproducible starting seeds: coordination polyhedra with cis/trans, fac/mer and axial/equatorial isomers for complexes; internal-coordinate seeds for molecules. Each geometry × multiplicity is one candidate. |
| `pcb-leaching library readiness` | Published COSMO files per level and collection, with readiness status. |
| `pcb-leaching turbomole harvest DIR…` | Records native evidence (templates, controls, basis/ECP blocks, radii, outputs) from existing TURBOMOLE/TmoleX jobs. Reads only. |
| `pcb-leaching turbomole verify-library` | Checks the installed basis library and `radii.cosmo` against the harvested evidence; verified families are then usable for elements without evidence. |
| `pcb-leaching turbomole protocols` | Protocol registry and which elements have native evidence per stage. |
| `pcb-leaching turbomole verify-inputs` | Compares generated `control` files with the harvested native ones. |
| `pcb-leaching turbomole plan / prepare RUN` | Plans candidate × stage jobs and writes native inputs. Blocked jobs carry a reason. No program is started. |
| `pcb-leaching turbomole run RUN` | **Starts TURBOMOLE.** Runs ready jobs in private attempt directories and validates each attempt (convergence, electronic state, `.cosmo` integrity, chemical identity). Supports workers, timeouts, bounded retries, resume and dry run. |
| `pcb-leaching turbomole collect RUN` | Selects the lowest-energy valid candidate per species and level and publishes it to `library/cosmo/<LEVEL>/` with provenance. |
| `pcb-leaching status RUN` | Job counts, failures and warnings from the run manifest. |
| `pcb-leaching cosmo-rs plan / check RUN` | Plans native COSMOtherm jobs (per-species probes, COSMObase benchmarks, affinity, activity-coefficient and salt jobs per medium) and applies the compatibility gate. `check` also reports the executable format, CTD hashes and COSMObase location. Nothing is started. |
| `pcb-leaching cosmo-rs prepare RUN` | Writes `job.inp` files (keywords checked against the protocol registry) and registers the jobs. |
| `pcb-leaching cosmo-rs run RUN` | **Starts COSMOtherm.** Re-checks the gate and file hashes, runs each job in its own attempt directory and validates the .out/.tab/.prf/.pot files. |
| `pcb-leaching cosmo-rs extract RUN` | Chemical potentials (from .out, cross-checked against .tab), transfer, water/peroxide effects, activity coefficients, native salt descriptors (checked against Σν·Mu), σ-profiles/potentials, COSMObase benchmark verdicts and classified native messages as CSV. Never starts COSMOtherm. |
| `pcb-leaching library qualify RUN` | Applies benchmark tolerances, message rules and the qualification policy (`definitions/qualification_policy.yaml`) to RUN's native evidence and writes `library/compatibility/`. A file is `validated` only for its exact bytes and CTD. |
| `pcb-leaching library compatibility` | Shows the matrix: status, validity scope and property modes per species and level. |
| `pcb-leaching report RUN` | Writes `runs/RUN/reports/summary.md` from the extracted data. |

Excel workbooks, figures and the full scientific report arrive in Milestone 3. Commands are
added only when they work.

## Run directories

`runs/` is git-ignored. The live runs are the ones production analyses read:

| Run | Role |
|---|---|
| `initial-screening` | production (Milestone 5 rerun with conformer ensembles, adopted 2026-12-05) |
| `initial-screening-s03-glycine` | S03 composition sensitivity (`docs/milestone-5-s03-sensitivity.md`) |
| `radius-kr0`, `radius-kr`, `radius-kr10` | metal-radius sensitivity, read by `tools/metal_radius_robustness.py` |

Milestone 6 (oxidative dissolution, first pass): `uv run python tools/milestone6_margins.py`
reads `production-mr` and the `radius-mr*` runs, `definitions/redox_reference.yaml` and
`configs/m6-client-inputs.yaml`, and writes `library/analysis/m6_*.csv`. See
[`docs/milestone-6-oxidative-dissolution.md`](docs/milestone-6-oxidative-dissolution.md).

Paper figures (Scheme 1, Figures 1–6 of the computational-rationale draft):
`uv run --group notebooks jupyter lab notebooks/paper_figures.ipynb`, then Run All. The notebook
reads `production-mr`, the σ-surface images exported from COSMOview (`library/cosmo/BP_TZVP_MR/*.png`,
transparent, same base name as the `.cosmo` file), `library/analysis/m6_*.csv` and
`configs/m6-client-inputs.yaml`, and writes PNG and PDF files to `runs/paper-figures/`.

Pilots, qualification and diagnostic runs, and earlier snapshots, are in `runs/_archive/`
(see its README). Their configs stay in `configs/`, so `mv runs/_archive/NAME runs/` restores one.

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
  definitions/        built-in curated tables, TURBOMOLE protocol registry, seed distances
  library/            species models, loader, static validation
  structures/         starting seeds, geometry helpers, chemical-identity checks
  turbomole/          native file parsers, evidence harvest, inputs, validation, pipeline
  execution/          SQLite job manifest and process runner (shared by native backends)
  compositions/       formulation catalog and composition resolver
  thermodynamics/     salt and reaction definition checks
  plotting/           sigma-surface rendering for report and paper figures
configs/              run configurations (pilot, initial-screening)
tools/                development tool that transcribed the spec tables
notebooks/            Jupyter notebooks (paper figures)
tests/unit/           deterministic tests; no proprietary software needed
tests/fixtures/       redacted native TURBOMOLE 2026 outputs used as regression fixtures
tests/fakes/          fake TURBOMOLE programs for pipeline tests (synthetic values)
library/turbomole/evidence/  harvested native evidence (no license data)
docs/                 installation, methodology, protocols, development notes
```

## Scientific scope (short)

Affinity descriptors are computed for **predefined** metal species at infinite dilution, with
a preference for electroneutral salt and transfer descriptors. They are not predictions of
equilibrium speciation, oxidative dissolution or leaching percentages. Every complex,
spin state, salt pairing and S03 acid/base scenario is a modeling hypothesis. See
[`docs/methodology.md`](docs/methodology.md).
