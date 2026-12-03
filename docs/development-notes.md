# Development notes

## Milestone 0: bootstrap and definition audit (2026-12-03)

### Gate summary

| Gate item | Status | Evidence |
|---|---|---|
| Package imports, console entry point | **passed** (Linux, Python 3.13) | wheel built with `uv build` (uv 0.11.32, `uv_build`), installed into an isolated venv, `pcb-leaching --version` / `library validate` / `compositions validate` run from outside the repo |
| CLI works | **passed** | `doctor`, `config show`, `library validate/collections/inspect`, `compositions validate`; 81 unit tests |
| Definitions validated | **passed** (static) | 0 errors; 3 expected warnings (one-coordinate diagnostic models `ag1_1_cl`, `cu2_1_cl`, `au1_1_cl`). Definitions fingerprint `a4fdac4ec58df004…` |
| Lint/format | **passed** | `ruff check .`, `ruff format --check .` (ruff 0.16.9) |
| `uv.lock` | **pending (user)** | build environment had no package-index access; run `uv lock` on the Mac and commit |
| Python 3.12 / macOS / Windows run | **pending** | CI workflow covers macOS, Windows and Linux once `uv.lock` exists |
| Coverage | **not measured** | `pytest-cov` was unavailable offline; CI runs it |
| Proprietary tools located | **blocked here, not verified** | the build environment cannot see `/Applications`; run `uv run pcb-leaching doctor --json --output docs/diagnostics/doctor-<host>.json` on the reference Mac and record the result below |
| Native protocols / CTDs | **unverified** | none inspected; see `calculation-protocols.md` |

### Definition audit (spec v1.0 Sections 4 and 6)

* **Inventory counts match the spec exactly.** There are 19 solvent/acid–base species
  (11 `solvent_components`, 8 `acid_base_components`), 11 bare ions, 75 core coordinated
  models (31 chloride, 15 hydrated, 29 mixed), 21 optional organic complexes (18 HBD,
  3 mixed chloride–HBD) and 0 peroxide complexes. That gives 86 default metal species and
  126 species in total.
* **Salts:** 107 one-metal electroneutral descriptors (86 core + 21 optional). Each one is
  checked for charge balance, exactly one metal atom and the Section 4.7 counterion
  convention (chloride for cations, choline for anions).
* **Reactions:** 138 in total. That is 104 core (75 formation + 29 exchange from the hydrated
  reference), 21 optional organic and 13 acid/base, matching the spec total. All are element-
  and charge-balanced, and core reactions use only default species.
* **Electron parity:** every candidate multiplicity is consistent with the all-electron
  count. ECP core electron counts are recorded in Milestone 1. ECP cores remove an even
  number of electrons, so the parity results are expected to hold, but this still has to be
  confirmed against the actual ECP definitions.
* **SMILES formal charges**, parsed without RDKit, agree with the stated charges for every
  molecular species and bare ion.
* **Finding 1, dihydrate molar mass:** the spec gives 126.07 g/mol for oxalic acid dihydrate.
  CIAAW 2021 weights, and the spec's own 90.03 + 2 × 18.015, give 126.064. This is a rounding
  artifact. The code uses full-precision values, so compositions are unaffected.
* **Finding 2, S01 water:** the provisional basis implies 40.507 wt% total water against the
  reported 40.58 wt% (−0.073 pp). Both values are kept and a warning is raised. A
  user-confirmed basis is required before S01 can be marked `confirmed`.
* **Composition fixtures:** the Section 6.2 mole-fraction fixtures (S01, S02, S03 with
  neutralization and zwitterionic glycine, S04) are reproduced with a maximum absolute
  deviation of 2.9 × 10⁻⁶, which is consistent with the spec's rounded molar masses. Mass
  balance (100 g) and electroneutrality hold to machine precision. A dry 1:2 ChCl:formic acid
  mixture resolves to 0.25/0.25/0.50.
* **S03** is blocked by default. Three named scenarios are defined, and `formal_reagents`
  (free hydroxide) stays blocked. Glycine is represented as either `gly` or `glyzw`, never
  both.
* **Optional open points from the spec, still unresolved:** the wt% denominator, the H2O2
  carrier-water convention, and the S03 composition hypothesis need user confirmation.

### Deviations from the proposed design (with rationale)

1. **Built-in definitions live in `src/pcb_leaching/definitions/`** (package data) rather
   than `data/curated/`. This keeps an installed wheel self-contained, so it can run against
   an external project directory. A project-level `data/curated/` remains available for
   user-defined extensions in a later milestone.
2. **Added `pcb-leaching config show [RUN]`** to make configuration precedence and run-config
   validation visible. It is not in the Section 12 table.
3. **Not yet registered:** `library build` (starting structures, Milestone 1), `library
   compatibility` / `library qualify` (Milestone 2), and the `turbomole`, `cosmo-rs`, `status`,
   `report` and `run` groups. Commands are added only when they work.
4. **`docs/input-output.md` and `docs/handbook.md`** are deferred until native formats are
   known (Milestones 2–3) to avoid placeholder documentation.
5. **`tools/materialize_spec_tables.py`** is the one-off transcription tool for the spec
   tables. A unit test checks that it reproduces the committed CSV files byte for byte.
6. **Dependencies are listed without invented version bounds** (except `pydantic>=2`).
   `uv lock` determines the exact versions.

### Next steps (to close Milestone 0 on the reference Mac)

```bash
cd "$HOME/Projects/pcb-leaching"
uv python install 3.12
uv lock && uv sync --locked
uv run --locked pytest
cp config.example.yaml config.yaml          # adjust if paths differ
mkdir -p docs/diagnostics
uv run pcb-leaching doctor --json --output docs/diagnostics/doctor-$(hostname -s).json
uv run pcb-leaching doctor
git add uv.lock docs/diagnostics && git commit -m "Lock dependencies; record installation diagnostics"
```

Record the following here: which paths were found, the CTD file names and hashes, the binary
format of `cosmotherm` (and whether a launcher is needed), the TURBOMOLE `bin/<arch>`
directories, and the location and version of the installed manuals. These feed the
Milestone 1 protocol registry.

### Installation diagnostics

*Not yet captured on the reference macOS installation.*
