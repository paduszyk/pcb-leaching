# Development notes

## Milestone 1: library and TURBOMOLE pilot (2026-12-03)

### Gate summary

| Gate item | Status | Evidence |
|---|---|---|
| Species metadata, collections | **done** (M0) | 126 species, static validation 0 errors |
| Starting structures | **done** | `library build`: 105 species, 135 seed geometries, 186 candidates (geometry × multiplicity). The 21 optional organic chelates are blocked (no chelate seed generator yet). All 17 molecular seeds reproduce their composition and bond graph |
| TURBOMOLE protocol | **reproduced from native evidence** | Vendor TmoleX 2026 templates plus 126 native job directories harvested from the reference TmoleX project. The generated `control` matches **57/57** comparable native reference controls (`turbomole verify-inputs`) |
| Native input preparation, execution, validation | **implemented, tested with a fake TURBOMOLE** | plan → prepare → run (attempts, manifest, timeouts, retries, dependencies) → validate → collect/publish. 52 new unit tests |
| COSMO library publication | **implemented** | `library/cosmo/<LEVEL>/<species>.cosmo` plus manifest with full provenance; readiness `unverified` |
| Native pilot run | **pending (user's Mac)** | This build environment cannot run macOS TURBOMOLE. Commands below |
| Evidence for H, C, N, O, Cl, Na | **missing** | The reference jobs contain only metal ions. One TmoleX template job with these elements is needed (see below) |
| BP_SVP_AM1 | **blocked** | reasons in `calculation-protocols.md` |

M1 is therefore complete on the software side. The gate ("representative valid files per
tested species class") needs the native pilot on the reference Mac.

### Findings from the native evidence

1. **TmoleX templates define the protocols.** COSMO-BP-TZVPD-FINE = BP/def-TZVP COSMO
   optimization → BP/def2-TZVPD FINE single point. COSMO-AM1-SVP = AM1 (MOPAC7 via
   `$turpac`) → BP/def-SVP single point. Both run with TURBOMOLE modules only, so COSMOconf
   is not needed.
2. **Large-core ECPs at def-TZVP/def-SVP.** Sn uses def-ecp with ncore 46 and Pb def-ecp with
   ncore 78, while def2-ecp has 28 and 60. Bare Sn(IV) at BP_TZVP has zero valence electrons;
   the vendor job failed ("Assignment of occupation numbers failed"), and
   `COSMO-BP-TZVPD-FINE_17/sn4` was run with a manual def2-TZVPP override, which is not the
   BP_TZVP protocol. The planner reports bare Sn(IV) at BP_TZVP as `unsupported`. Sn(IV)
   complexes run, with a large-core caveat. This is the Sn(IV) troubleshooting case of spec 5.3.
3. **The vendor chain does not stop on failure.** In `COSMO-BP-TZVPD-FINE_17/cu2` the TZVP step
   ended in `GEO_OPT_FAILED` (SCF not converged) and TmoleX still ran the FINE step and wrote
   `out_fine.cosmo`. Here, a FINE job for a polyatomic species runs only after its TZVP job
   validated.
4. **Spin states chosen automatically by ridft** agree with the spec's first candidate for
   every ion: Cu²⁺ doublet, Ni²⁺ triplet, Fe²⁺ quintet, Fe³⁺ sextet, Au³⁺ triplet (⟨S²⟩ 2.0).
   The backend sets them explicitly and checks them after the run.
5. **AM1 step forces singlet.** `$turpac … mult 1.0` gives MOPAC `SINGLET` for Cu²⁺. This
   blocks BP_SVP_AM1 for open-shell species.
6. **`.cosmo` units.** Segment areas are in Å², while `$cosmo_data` area and volume are in
   bohr²/bohr³; this was verified analytically on bare ions.
7. **License text in outputs.** `ridft` output headers contain the license customer and ID.
   Test fixtures are redacted, and the evidence store keeps no program output.
8. **Serial build.** ridft reports "Program not compiled with OMP parallelization", so
   `cpus_per_job` is fixed at 1.

### First native runs on the reference Mac (2026-12-03)

* `$TURBODIR/scripts/sysname` exits with status 1 outside TmoleX. `bin/` holds
  `i686-apple-darwin` (serial, used by TmoleX) and `i686-apple-darwin_smp`. The runner now
  takes the only serial directory and exports `TURBOMOLE_SYSNAME` for jobex.
* ridft runs from the command line, and the license is accepted outside TmoleX.
* The explicit occupation is honored natively: ridft reports "Use orbital occupation from the
  input file" with 14 occupied alpha orbitals for Cu²⁺.
* Bare Cu²⁺ at BP_TZVP: the SCF did not converge in 200 iterations. The energy oscillated
  between −1640.1529 and −1640.1561 Eh, and the HOMO–LUMO gap was 5·10⁻⁴ Eh (d⁹ hole switching
  between orbitals). The validator rejected it (`scf_failed`). An SCF rescue ladder on retry
  was added (see `calculation-protocols.md`).

### Installed TURBOMOLE library (read access granted 2026-12-03)

* `turbomole verify-library` reads `$TURBODIR/basen`, `jbasen` and
  `calculate_3.1_darwin/radii.cosmo`. All 14 harvested basis/auxiliary/ECP families are
  reproduced numerically for all 10 harvested metals, and all harvested radii match. This makes
  H, C, N, O, Cl and Na available without a TmoleX job. The TmoleX step in the commands below
  is no longer required, but still useful as native reference controls for organic species.
* `radii.cosmo` marks the radii of Na, Fe, Ni, Cu, Ag, Sn and Au as "some guess" (quality 0)
  and Al and Pb as "reasonable guess". Only H, C, N, O and Cl (and S, Br, F) are optimized.
* The vendor `calculate` driver definitions (`DEF_FILES/BP-TZVP-COSMO.def`,
  `BP-TZVPD-FINE-COSMO-SP.def`) agree with the TmoleX templates on every physical setting.
  `calculate_3.1_darwin/TURBO.pm` drives `define` (`b all <basis>`) and also writes `.energy`
  files; this is relevant to the Milestone 2 companion-file question.

* `library/turbomole/` (harvested evidence and the library verification) is git-ignored. It
  is regenerated from the local TmoleX project and TURBOMOLE installation, and published COSMO
  manifests record the hash and source of every basis block used.

### Design decisions and deviations

* **Native-evidence basis provider.** Basis, auxiliary and ECP data come from blocks that
  TURBOMOLE wrote for the named basis on this installation, stored by content hash. `define`
  is not driven through an unverified dialog, and `$TURBODIR/basen` is not read with a guessed
  format.
* **Explicit occupation** instead of "Automatic (RHF/UHF)", so every candidate multiplicity is
  actually computed.
* **Monatomic species**: one ridft single point, not a one-atom jobex.
* **Organic chelates** (`metal_hbd_complexes`, `metal_chloride_hbd_complexes`, all opt-in) have
  no seed generator yet and are reported as blocked.
* **Seed distances** (`definitions/metal_ligand_distances.csv`) are rounded typical values,
  marked as initial guesses; they are not citations. Optimization refines them, and the
  ligand-loss check allows 1.35 × the seed distance.
* **Pilot run config** now selects `BP_TZVP` and the opt-in `BP_TZVPD_FINE`; FINE reuses the
  TZVP geometry, so it adds only single points.
* **New command groups:** `library build`, `library readiness`, `turbomole harvest |
  protocols | verify-inputs | plan | prepare | run | collect`, `status`.

### Commands to run on the reference Mac

```bash
cd "$HOME/Projects/pcb-leaching"
uv sync --locked
uv run --locked pytest -m 'not integration and not slow'
uv run pcb-leaching library build
# Harvest native evidence from the TmoleX project that holds the reference jobs:
uv run pcb-leaching turbomole harvest "<TmoleX project directory>" --name tmolex-reference
uv run pcb-leaching turbomole verify-inputs          # expect: match for all comparable jobs
uv run pcb-leaching turbomole verify-library         # expect: all families verified
uv run pcb-leaching turbomole protocols              # shows which elements still lack evidence
```

**One-off TmoleX step (needed for H, C, N, O, Cl, Na):** in TmoleX, run the vendor template
`COSMO-BP-TZVPD-FINE` on a few small molecules in the same project, for example water,
chloride, choline and Na⁺ (and malonic acid if convenient). Then harvest again and rerun
`verify-inputs`. These jobs also serve as the native reference controls for organic species
(spec 5.5.2).

Then run the pilot (this starts TURBOMOLE):

```bash
uv run pcb-leaching turbomole plan pilot
uv run pcb-leaching turbomole prepare pilot
uv run pcb-leaching turbomole run pilot --species cu2 --level BP_TZVP --workers 1   # smoke test
uv run pcb-leaching status pilot
uv run pcb-leaching turbomole run pilot --workers 2 --timeout-minutes 240
uv run pcb-leaching turbomole collect pilot
uv run pcb-leaching library readiness
```

If `turbomole run` cannot find the binaries, set `software.turbomole.sysname: i686-apple-darwin`
in `config.yaml` (the directory TmoleX used). If ridft reports a license problem outside
TmoleX, record the message here. The license setup for command-line runs has not been checked.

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
