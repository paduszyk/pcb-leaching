# Calculation protocols

The machine-readable registry is
[`src/pcb_leaching/definitions/turbomole_protocols.yaml`](../src/pcb_leaching/definitions/turbomole_protocols.yaml).
Every setting in it comes from native evidence on the reference installation. Nothing in it is
guessed from manuals of other programs or other versions. Show it with
`pcb-leaching turbomole protocols`.

## Evidence used (2026-12-03)

| Source | What it fixes |
|---|---|
| TmoleX 2026 template `COSMO-BP-TZVPD-FINE.xml` (SHA-256 `2b096c16…`) | Step `COSMO_TZVP`: BP (`b-p`), grid `m3`, RI on, no dispersion, def-TZVP, COSMO on with the default cavity, `jobex` geometry optimization (200 cycles, energy 10⁻⁶, gradient 10⁻³). Step `COSMO_TZVPD_FINE`: def2-TZVPD single point, FINE cavity, inner cavity removed. |
| TmoleX 2026 template `COSMO-AM1-SVP.xml` (SHA-256 `0bf62cb0…`) | Step `COSMO_AM1`: AM1 (MOPAC7) through TURBOMOLE `$turpac`, `jobex -level turpac`. Step `COSMO_SVP_AM1`: BP/def-SVP COSMO single point. |
| 126 native TURBOMOLE 2026 job directories in the reference TmoleX project | The exact `control` groups TmoleX writes for each step, basis/auxiliary/ECP blocks, COSMO radii, module calls (`jobex -level scf -ri -c 200 -energy 6 -gcart 3`), binary directory `bin/i686-apple-darwin`, `.cosmo` layout and units, and how ridft reports convergence and occupation. TURBOMOLE reports itself as rev. V8-0, built without OMP parallelization. |

`pcb-leaching turbomole harvest` records this evidence under `library/turbomole/evidence/`.
Basis blocks are stored by content hash, and the reference `control` files are kept for comparison.
No license data is stored. `ridft` output is not copied, because its header contains the
license customer and ID.

### Which reference jobs are needed

The evidence does not have to come from one particular TmoleX project. Any directory of jobs
qualifies if TURBOMOLE on the same installation wrote it with the unmodified vendor templates;
`turbomole harvest` reports whether it found the templates with the pinned SHA-256. Several
harvests can be combined. The evidence must contain at least one element per basis, auxiliary
or ECP family that the library reader is to be verified for. For the current protocols, the
bare metal-ion jobs cover def-TZVP, def2-TZVPD, def-ecp and def2-ecp. Job fingerprints depend only on
the generated inputs, not on which project they came from. Re-harvesting or adding unrelated
jobs therefore does not invalidate completed calculations. A changed block or radius that
enters an input does.

## Registered protocols

| Level | Target CTD | Status | Stages |
|---|---|---|---|
| `BP_TZVP` | `BP_TZVP_26.ctd` | native_evidence | `tzvp_cosmo`: BP86/def-TZVP RI, conductor COSMO (`klamt`, rsolv 1.3, refind 1.3), `jobex` optimization. The final `out.cosmo` is the library file. |
| `BP_TZVPD_FINE` | `BP_TZVPD_FINE_26.ctd` | native_evidence, opt-in | `tzvp_cosmo` (shared with `BP_TZVP`), then `fine_sp`: BP86/def2-TZVPD RI single point with `use_contcav`, `isorad`, `$cosmo_isorad` and `weight derivatives`. The file must report `cav. vers.:fine`. |
| `BP_SVP_AM1` | `BP_SVP_AM1_26.ctd` | **blocked** | AM1 COSMO geometry (`$turpac`) → BP86/def-SVP COSMO single point. Blocked for the reasons below. |

"native_evidence" means that the generated inputs reproduce the vendor template and its native
outputs. A file is still **not** qualified for production until the COSMOtherm checks of
spec 5.5.4 (Milestone 2) pass. Published files therefore get readiness `unverified`.

### Why BP_SVP_AM1 is blocked

* The vendor AM1 step writes `$turpac … mult 1.0` for every species, and MOPAC ran Cu²⁺ as
  `SINGLET` (`mop.out`). Open-shell species would not be computed in their target state.
  No vendor evidence documents a corrected `$turpac` input.
* AM1 (MOPAC7) parameters for the project metals have not been verified.
* def-SV(P) and def-SVP use the def-ecp with 46 core electrons for Sn. Bare Sn(IV) then has no
  valence electrons, and ridft failed with "Assignment of occupation numbers failed".

The AM1 step itself *can* run within TURBOMOLE, so the protocol is not ruled out. It can be
unblocked per species class once native AM1 evidence for closed-shell organics exists.

## Vendor protocol definitions in the installation

The `calculate` driver (`$TURBODIR/calculate_3.1_darwin/DEF_FILES`) defines `BP-TZVP-COSMO`
(b-p, def-TZVP, RI + MARI-J, COSMO 1, optimization), `BP-TZVPD-FINE-COSMO-SP` (b-p,
def2-TZVPD, COSMO 3 = "radii based isosurface cavity (FINE level, single points only)") and
`AM1-COSMO` / `BP-SVP-COSMO-SP`. Both drivers read the radii from `radii.cosmo`. These agree
with the TmoleX templates on every physical setting. They differ only in resource and
iteration limits (calculate: 80 SCF iterations and `ricore 200`; TmoleX: 200 and 500); the
registry keeps the TmoleX values.

## How inputs are built

1. **Basis data from native evidence or the verified installed library.** `basis`, `auxbasis`
   and the ECP blocks are copied from blocks that TURBOMOLE itself wrote (harvested evidence).
   For elements without evidence they are read from `$TURBODIR/basen` and `jbasen`, resolving
   aliases and `->` includes. The library is used only for basis/auxiliary/ECP families that
   `turbomole verify-library` verified: every harvested element of the family must be
   reproduced numerically. On the reference installation all 14 harvested families verify
   (10 metals; def-SV(P), def-SVP, def-TZVP, def2-TZVP, def2-TZVPP, def2-TZVPD basis and
   auxiliary sets, def-ecp, def2-ecp). A changed library file makes the verification stale and
   disables the library. Evidence blocks take precedence, and each job records where every
   block came from. If any piece is missing, the job is blocked with the reason; nothing is
   approximated.
2. **ECP pairing as observed.** TmoleX pairs def-* bases with `def-ecp` and def2-* bases with
   `def2-ecp`. An ECP is used exactly when the evidence holds one for the element:

   | Element | def-ecp ncore (TZVP/SVP) | def2-ecp ncore (FINE) |
   |---|---|---|
   | Ag | 28 | 28 |
   | Sn | **46** | 28 |
   | Au | 60 | 60 |
   | Pb | **78** | 60 |
   | Al, Fe, Ni, Cu | all-electron | all-electron |

   Consequences: bare Sn(IV) has **no valence electrons at BP_TZVP**, so it is reported
   `unsupported` (the vendor run failed; the user's manual def2-TZVPP workaround is not the
   BP_TZVP protocol). Sn(IV) complexes and all Pb species run with large-core ECPs at BP_TZVP.
   At FINE, bare Sn(IV) is feasible (18 valence electrons).
3. **COSMO radii** are the values TmoleX wrote into `$cosmo_atoms`. For other elements they
   come from the vendor `radii.cosmo` of the calculate driver, used only if it reproduces every
   harvested radius; on the reference installation it does. The file carries a quality flag,
   which is recorded per job and in the library manifest:

   | Element | Radius (Å) | Vendor quality |
   |---|---|---|
   | H, C, N, O, Cl | 1.30, 2.00, 1.83, 1.72, 2.05 | optimized |
   | Al, Pb | 2.153, 2.36 | reasonable guess |
   | Na, Fe, Ni, Cu, Ag, Sn, Au | 1.755, 2.223 (Sn 2.55) | some guess |

   The cavities of all the bare and complexed transition metals, Sn and Na therefore rest on
   radii that the vendor itself marks as guesses. This matters for the COSMO-RS
   interpretation of metal-ion results (spec 5.3). Whether the CTD files expect these radii is
   checked against COSMOtherm in Milestone 2.
4. **Explicit electronic state.** The template's "Automatic (RHF/UHF)" is replaced by
   `$closed shells` or `$uhf` + `$alpha/$beta shells` for the candidate multiplicity, using the
   valence count after the ECP cores. After the run, the occupation ridft reports must equal
   the target. For every reference ion the automatic choice equals the spec's first
   multiplicity, and the explicit form reproduces it exactly.
5. **Monatomic species** run as one `ridft` single point with the same settings. TmoleX instead
   "optimizes" one atom with `jobex`. For Cu²⁺ that path ended in `GEO_OPT_FAILED` from an SCF
   failure while the template still went on to the FINE step.
6. **SCF rescue on retry.** A job retried after an SCF failure (automatically within a run,
   or with `--retry-failed` in a later run) gets the next level of the registry's `scf_rescue` ladder: stronger `$scfdamp`, a larger
   `$scforbitalshift` and a higher `$scfiterlimit`. Level 1 is damping start 1.5 with shift
   0.3 and 400 iterations; level 2 is start 5.0 with shift 0.5 and 600 iterations. These change only
   how the SCF reaches its solution, so the functional, basis, cavity, occupation and validation
   are unchanged. The prepared input stays untouched; the attempt's control and the published
   manifest record the level used. Reason: bare Cu²⁺ (d⁹) oscillates for 200 iterations with a
   HOMO–LUMO gap of 5·10⁻⁴ Eh under the template settings, both in our first native run and in
   the vendor `COSMO-BP-TZVPD-FINE_17/cu2` job.
7. **Geometry restart on retry.** An optimization that stopped at jobex's cycle limit
   (`geometry_not_converged`) or was interrupted continues on retry from the attempt's last
   complete `coord` with the same atoms. Control file, convergence criteria and cycle limit
   are unchanged; only the starting point differs, and it is recorded (`restart_from`).
   Reason: the hydrated Cu(II) chloride complex reached 200 cycles with the gradient
   oscillating around the 1e-3 threshold in the first native pilot.
8. **Resource settings** (`$maxcor`, `$ricore`) are kept as TmoleX wrote them. One CPU per job
   is enforced because the build reports no OMP parallelization.

`pcb-leaching turbomole verify-inputs` rebuilds the `control` for every harvested reference
job and compares it group by group with the native file. Post-run groups and TmoleX
bookkeeping (`$title`, `$subtitle`, `$tmole`, `$cosmo_out` file name, `$maxcor`) are ignored.
On the reference evidence, **57 of 57 comparable reference jobs match** (11 metal ions;
`tzvp_cosmo`, `fine_sp` and the blocked `svp_sp`). Pd and Zn are outside the project element
table. AM1/turpac steps, failed jobs and manual basis overrides are not comparable.

## Validation of every finished stage

A stage is valid only if all of the following hold. Any failure gets a category in the manifest.

| Check | Failure category |
|---|---|
| All programs exited 0, with no timeout or interruption | `process_failed`, `process_interrupted` |
| `jobex`: `$convergence reached`, no `GEO_OPT_FAILED` | `geometry_not_converged` |
| Final SCF: "convergence criteria satisfied", no ridft error markers | `scf_not_converged`, `scf_failed` |
| Post-run occupation equals the target multiplicity; ridft charge equals the species charge | `electronic_state_changed`, `charge_mismatch` |
| `.cosmo`: all sections present, ε = ∞, segment count, finite values, atom references, positive areas, Σ segment area = `area` (bohr², see below), Σ segment charge = total screening charge, Gauss law (total ≈ −charge within 0.01 e), atoms and coordinates equal to the final geometry, basis label, functional, FINE cavity when required | `cosmo_invalid`, `missing_output` |
| Chemical identity: organic bonds unchanged (catches proton transfer), no donor beyond 1.35 × its seed M–L distance, no non-donor heavy atom closer to the metal than a donor | `identity_changed` |

Reported but not failing: spin contamination (|⟨S²⟩ − S(S+1)| > 0.1), and a change of
coordination polyhedron while composition and donor count are kept.

**Native unit convention (verified on the reference files):** segment areas are in Å², while
`area` and `volume` in `$cosmo_data` are in bohr² and bohr³. For a bare ion the summed segment
area is 4πR² in Å², and `area` is the same value in bohr².

## Selection and publication

For each species and level, `turbomole collect` takes the valid final-stage jobs of all
candidates (geometries × multiplicities). It selects the lowest COSMO total energy. Spin states
are compared by raw BP86 energies, which is the declared screening approximation of spec 5.2
step 7; all alternatives and their relative energies are recorded. The `.cosmo` file is copied
byte for byte to `library/cosmo/<LEVEL>/<species>.cosmo`, together with the final `coord`. A
manifest entry records protocol, CTD, registry and evidence hashes, basis/ECP block hashes,
radii, TURBOMOLE version, energies, identity data, source job and attempt, alternatives,
rejected candidates and readiness `unverified`. The vendor template has no gas-phase step, so
no `.energy` companion exists. Whether a property mode needs one is a Milestone 2 question.

## Still unverified (Milestone 2 or later)

* Whether `BP_TZVP_26.ctd` and `BP_TZVPD_FINE_26.ctd` accept these files, and with which
  radii and element parameters; copper support in particular.
* Whether COSMOtherm needs gas-phase `.energy` files for the planned property modes.
* `$coord_rad` coordinates are read as bohr. That is consistent for bare ions but not yet
  checked on a polyatomic native file; a mismatch fails closed (`coordinates` check).
* Windows execution of TURBOMOLE (no Windows evidence).

## COSMOtherm 2026 native protocols (Milestone 2)

Source: the installed *BIOVIA COSMOtherm 2026 Reference Manual* (390 pages) and the vendor
example inputs under `COSMOtherm/EXAMPLES`. The machine-readable registry is
`src/pcb_leaching/definitions/cosmotherm_protocols.yaml`. Every entry carries the manual page
and the status `manual`. None is `native_verified` yet, because COSMOtherm has not been run.

### What the manual settles

| Question (spec 8.2) | Manual answer | Page(s) |
|---|---|---|
| Which chemical potential is printed? | Ben-Naim's **pseudo-chemical potential** μ − RT ln x. It is finite at infinite dilution. The liquid free energy is E_COSMO + dE + Mu. The .out file always prints the uncorrected Mu; binary tables add a separate mu + RT ln x column. | 9, 247, 270–271 |
| Units | kcal/mol by default. `UNIT=SI` gives kJ/mol, kPa, e/nm² and kJ/(mol nm²) in .out/.tab/.prf/.pot. The builder always writes `UNIT=SI`, and the runner rejects any other unit. | 23, 271 |
| IDAC reference state | The pure compound for neutral species. For **ions**, infinite dilution in the solvent, so an ionic IDAC is 1 by construction. IDACs are therefore reported for neutral solutes only. | 105–106 |
| Native salt screening | `solub` with `nsalt={…} salt_n={…}`: log10 x = [(μ_AC(0) − μ_AC(s)) − max(0, ΔG_fus)]/ν_tot/(RT ln 10). μ_AC(0) is the stoichiometric ion mix (the pure liquid salt) and μ_AC(s) is infinite dilution in the solvent. ΔG_fus defaults to 0, which treats the salt as an ionic liquid. The output uses the "one substance" frame unless `pr_ILtern` is set. If a salt component is also a solvent component, COSMOtherm solves the equilibrium and notes this in the table. | 137–140 |
| Mole-fraction basis for ions | "Sum of ions": each ion is its own compound. This is the project's individual-constituent basis. | 339–342 |
| Level check | COSMOtherm compares the QM level in each file's `$info` line with the CTD and stops with error 35 on a mismatch. `awps` would override this; the builder never writes it. | 27, 272 |
| Charge neutrality | Error 71 stops a non-neutral mixture. `IGNORE_CHARGE` would override this; the builder never writes it. | 274 |
| Unknown keywords | They are silently ignored. The builder therefore refuses any keyword that is not in the registry. | 15 |
| Gas-phase `.energy` files | Needed only for gas-phase properties (vapour pressure, Henry, ΔG_solv). The planned modes do not need them. For FINE, only the XYZ format is accepted. | 58–59 |
| Metal parameters | van der Waals parameters are optimized for H, C, N, O, F, S, Cl, Br and I only. Other elements use "reasonable guesses". This bears on Cu, Ag, Sn and the other metals and must be judged from native warnings. | 7 |

### Job design

| Kind | Content | Purpose |
|---|---|---|
| `probe` | One species at infinite dilution in project water at 298.15 K, with `sprf` | Per-species native probe (spec 5.5.4). The same species is left out of downstream jobs if its probe fails for file-specific reasons. Licence, setup, launch and timeout failures do not exclude it. |
| `benchmark` | A project file and the licensed COSMObase file of the same species, both in project water at 298.15 K, with `sprf` | Protocol comparison against a trusted reference. The examples name `h2o_c0`, `cl_anion_c0`, `na_cation_c0`, `formicacid_c0` and `glycine_c0`. Tolerances are not yet set. |
| `affinity` | One medium, with every usable solute at x = 0, `ctab` (+ `spot`) | Mu of solutes (infinite dilution) and of the constituents (finite x). Also the σ-potential of the medium. |
| `gamma` | `gamma xg={medium}` | Activity coefficients: neutral solutes at infinite dilution and constituents at finite composition. |
| `salt` | `solub xs={medium} nsalt={…} salt_n={…}`, one line per salt | Native salt screening with ΔG_fus = 0. Shared counterions (Cl⁻, Ch⁺ in the DES) are flagged. |

The media are the reported formulation (provisional basis), its A (dry) and B (hydrated)
variants, and pure water at each formulation temperature. C is identical to the reported
composition and is not run twice. A medium job depends on the probes of all its compounds.

### Execution and validation

The runner starts `[cosmotherm, job.inp]` in a fresh attempt directory with a minimal
environment. It does not set `COSMOTHERM_HOME`, because `cdir` and `ldir` are given in the
input. Before each start it re-checks the compatibility gate and the SHA-256 of every COSMO
file. An attempt is `completed` only when:

* the exit status is 0, and no error code appears on the console or in the .out file;
* every planned mixture has a result at the planned temperature (±0.01 K), with Mu for every
  compound in kJ/mol;
* the requested .tab (`ctab`, `gamma`, `solub`), .prf (`sprf`) and .pot (`spot`) files exist;
* the .out file names the planned CTD as the parameter file it read;
* COSMOtherm's own `job_status.xml` reports every section `finished`, with finished counts
  equal to planned counts (seen natively on 2026-12-04).

Error codes are classified from manual Section 4.1 as `persistent`, `setup`, `license` or
`unknown_error`. A launch failure with "Bad CPU type" (EBADARCH) is reported as
`rosetta_required`, with the instruction to install Rosetta 2. Nothing is installed
automatically. Warnings are stored with the attempt for the qualification review.

### Confirmed by the first native run (2026-12-04)

The water probe at BP_TZVP (fixture `tests/fixtures/cosmotherm/2026/probe_wat_bp_tzvp`,
license lines redacted) confirms the following:

* COSMOtherm 2026 (build 26.0.0) starts under Rosetta and accepts the license with `cdir`/`ldir`.
* The .out line formats match manual Example 4-2. The .tab compound table has a preamble
  (`Property/Settings/Units  job N : … ;`), a blank line, then a header whose chemical-potential
  column is `mu` (lower case). Tables are matched to mixtures by `job N`.
* `.prf`: s from −3 to 3 e/nm² in steps of 0.1. Σ p(s) equals the molecular area in Å², so
  p(s) is the area in Å² per bin, also with `UNIT=SI`. Extraction checks this sum against the
  Area column of the .tab file.
* The project water file passes COSMOtherm's level check for `BP_TZVP_26.ctd`; there is no
  error 35.
* The header line of `BP_TZVP_26.ctd` calls the file `BP_TZVP_25.ctd`. The file name, size and
  hash are as installed; this is noted, not corrected.

### Confirmed by the BP_TZVP pilot set (2026-12-04)

* The activity-coefficient, salt-solubility and σ-potential layouts (`cosmotherm/adapters.py`).
* Salt `mu(solv)` = Σ ν_i Mu_i of the same medium (shared ions at finite-x Mu, no RT ln x).
  The native and reconstructed descriptors therefore agree under this convention.
* A one-component `nsalt` is not a salt for COSMOtherm. The planner no longer writes one.
* Infinitely dilute ions in a neutral medium do not trigger error 71.
* Water and chloride agree with their COSMObase counterparts (see development notes).

### Still unverified

* The FINE level (no native run yet).
* Metal qualification: COSMOtherm flags every Cu, Ag and Sn species as having low-quality
  parameters. This is a decision for the user (development notes, "Open decisions").
* The COSMObase file names for choline, malonic acid and H₂O₂.
