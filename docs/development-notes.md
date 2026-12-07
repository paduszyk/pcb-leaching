# Development notes

## Milestone 3: initial production screening readiness (started 2026-12-04)

### Decision: BP_TZVP only (2026-12-04)

The initial screening uses **BP_TZVP only**. BP_TZVPD_FINE stays unqualified and blocked for
production until the questions to BIOVIA are answered (Milestone 2, "FINE benchmark
mismatch"). This follows spec 5.5.1: "if only one level can be qualified ... deliver that
level with transparent coverage and block the others". Consequences:

* `configs/initial-screening.yaml` already selects `levels: [BP_TZVP]`; the gate refuses FINE.
* No FINE single points are planned, so the TURBOMOLE plan only needs the BP_TZVP stage.
* The level comparison of spec 13.3 is deferred. Robustness of metal results comes from
  within BP_TZVP instead: a solvent ranking must hold across the forms of one metal (spec
  13.2). The pilot showed that BP_TZVP and FINE can disagree in sign for Cu species, so a
  ranking that changes with the species form is reported as not robust.
* Every report states "BP_TZVP only; FINE unqualified (COSMObase benchmark mismatch)".
* FINE can be added later without redoing anything: it needs FINE single points on the
  existing BP_TZVP geometries and a new `library qualify` run.

### Planning inputs found on 2026-12-04 (to resolve before production)

1. **Solvent components are missing from `initial-screening.yaml`.** It selects only the four
   metal collections. Water, H₂O₂, choline, chloride and the acids must be calculated and
   qualified too, or every medium is blocked. Add `solvent_components`. `gly`, `glyzw`, `na`
   and `oh` are needed only for S03; `oh` only for the blocked formal-reagent scenario.
2. **Compositions:** `allow_provisional_compositions: false` blocks all four formulations in
   production, leaving only the water reference. Either the wt% basis is confirmed (spec
   6.1), or provisional compositions are allowed explicitly and labelled provisional.
3. **S03:** blocked until a scenario is chosen (e.g. `neutralization_zwitterion`).
4. **Size at BP_TZVP:** 97 species (11 solvent components plus 86 metal species) and 178
   candidates (geometry × multiplicity); 14 species / 22 candidates are already done in the
   pilot. By metal: Fe 62, Au 23, Cu 20, Sn 20, Ni 14, Pb 11, Al 9, Ag 8 candidates. The 21
   organic chelates stay blocked (no seed generator) and are opt-in anyway.
5. **Cost basis (pilot, BP_TZVP stage, final attempts):** atoms and small chlorides take
   seconds to under a minute; four-coordinate mixed Cu complexes 2–6.5 min; Cu(H₂O)₆²⁺
   1.9 min; choline 13 min (flexible). Six-coordinate mixed complexes needed retries and still
   failed (`cu2_2_cl_4_wat`). The planner gives no timing estimate yet; it will be derived
   from the pilot manifest rather than guessed. COSMOtherm cost is negligible (56 jobs in
   about 2 min).

### Planning work (2026-12-04)

Plan and recommendations: `docs/production-plan.md`.

* **Item 1 resolved:** `solvent_components` added to `initial-screening.yaml` (97 species, 178
  candidates). `turbomole plan` now resolves every selected medium (ignoring the provisional
  gate, which does not change the constituents) and lists constituents that are not in the
  species selection, with the media they would block; `--strict` fails on them. S03 without a
  scenario is reported as unresolved. The neutralization scenarios need `hmal`, which is in the
  optional `acid_base_components` collection; the config comment says to add it by ID.
* **Qualification run:** the production gate admits only validated files, so a production run
  cannot probe its own unverified files. `configs/initial-screening-qualification.yaml` is the
  same selection with `purpose: qualification`; a unit test keeps species and media identical.
* **Cost estimate from the pilot** (`turbomole/estimate.py`, printed by `turbomole plan`,
  `--estimate-from RUN`, default `pilot`): candidates are grouped by a definition-based class
  (monatomic; molecule by atom count; metal complex by coordination number and ligand set) and
  take the measured times of completed pilot jobs of the class (last attempt; also the sum of
  all attempts). An unmeasured class borrows the measured class of the same family with the
  nearest mean atom count, reported separately as a proxy. A class whose pilot jobs never
  completed gets no estimate. Result for initial-screening: measured classes (91 candidates)
  2.1 h median, 2.8 h upper; proxies (34) 45–66 min; **the 53 CN6 Cl+H₂O candidates are not
  estimable** (0 of 4 Cu pilot jobs completed, 2.6 h spent).
* **Ranking robustness (spec 13.2)** (`thermodynamics/rankings.py`, run by `cosmo-rs
  extract`): per level, descriptor (species transfer, salt transfer) and temperature, media are
  ranked for each species form of a metal; forms are compared pairwise on common media with
  Spearman's rho, Kendall's tau-b, top-1 Jaccard overlap and the largest rank shift. Ties are
  values within 0.01 kJ/mol (average ranks). Coefficients need ≥ 3 common media; < 5 is
  flagged as a small sample. A metal is *robust* if every pair has rho ≥ 0.8 and all forms
  share the best medium. Outputs: `solvent_rankings.csv`, `ranking_robustness.csv`,
  `ranking_verdicts.csv`, and a report section. This stays within the relative
  same-species validity of metal files: each form is only ranked against itself across media.
* **Pilot re-extracted (diagnostic, 3 s02 media, small samples):** Cu is *not robust* at either
  level (species transfer min rho −0.5 at BP_TZVP; salt transfer −1.0); the Sn(IV) pair is
  robust at BP_TZVP and not at FINE. With three media of one formulation this mostly tests the
  water and peroxide response, not a solvent ranking, but it already shows that Cu conclusions
  will depend on the species form.
* **Report header** names the qualified levels from the compatibility matrix
  ("BP_TZVP only; BP_TZVPD_FINE unqualified (...)").
* **Gaps found:** Al, Au, Fe, Ni and Pb have never been through COSMOtherm, so their native
  messages are not yet covered by the qualification policy; no six-coordinate mixed complex
  has completed for any metal. A short second pilot is recommended (production plan).

### Decisions and second pilot set-up (2026-12-04)

* **Composition basis confirmed** by the user: 100 g total mixture, wt% of pure H₂O₂, added
  water and additives on that total, no separate carrier water. New mass basis
  `total_mass_100g` (status `confirmed`) is the default; `provisional_total_mass_100g` stays
  as the record of the Milestone 1–2 pilot (identical arithmetic). The resolver now takes the
  worse of basis and scenario status, so a selected S03 acid/base hypothesis remains
  `provisional` on a confirmed basis. The report's composition line is now derived from the
  medium statuses of the extracted rows instead of a fixed "provisional" sentence.
* **S03: `neutralization_zwitterion`** selected; `hmal` added by ID to `initial-screening` and
  its qualification twin (98 species, 179 candidates). `allow_provisional_compositions: true`
  in production now admits only the S03 media, which stay labelled provisional.
* **Second pilot approved:** `configs/pilot2.yaml` (16 species, 29 candidates; see
  `docs/production-plan.md`). Not started: TURBOMOLE and COSMOtherm run only on the Mac.

### Second pilot results (2026-12-04)

`runs/pilot2` (archived 2026-12-07: `runs/_archive/pilot2`), BP_TZVP, purpose qualification. TURBOMOLE 27/29 candidates completed; COSMOtherm
all 37 planned jobs completed (the three S03 A_dry jobs are blocked by design). Mu .out/.tab
agree 135/135; salt reconstruction 30/30; benchmarks wat, cl and **na** (new) pass.

* **Six-coordinate mixed complexes converge for Al, Fe and Ni** (10/10 candidates; two needed
  one retry after `geometry_not_converged`). Times 1–26 min per attempt, Fe(III) slowest. The
  pilot-1 failures are Cu(II)-specific (axial water loss).
* **Two SCF failures**, both on candidates that lie far above the selected state:
  `au3_4_cl` sqpl triplet and `ni2_4_cl` tetrahedral singlet (3 attempts each). The species are
  covered by their other candidates.
* **Selected states are high spin** wherever spin alternatives exist: `ni2_4_cl` td triplet
  (square-planar singlet +38.9 kJ/mol), `fe3_4_cl` td sextet (quartet +105, doublet +155,
  both spin-contaminated), `fe3_3_cl_3_wat` fac sextet (mer sextet +10.7). The cis isomers of
  `ni2_2_cl_4_wat` (+80.6 for trans) and `al3_2_cl_4_wat` (+70.7 for trans) are strongly
  favoured; likely intramolecular Cl···H–O(water) contacts in the isolated cluster, to keep in
  mind when reading these species.
* **Qualification:** 15 of 17 pilot-2 species validated (metals `relative_same_species`).
  Two are blocked by unclassified native messages:
  * `au3_4_cl`: "Radius for Element Au ... differs from the default COSMOradius". The project
    file uses the TURBOMOLE vendor radius 2.223 Å (`radii.cosmo`, "some guess", the same value
    TmoleX writes). Cu, Fe, Ni and Ag use the same 2.223 Å without this note, so the CTD's
    default Au radius is different. This is a cavity-protocol question (spec 5.3, 5.5.3), not a
    harmless note: **decision required**, after reading the CTD's Au radius.
  * `al3_2_cl_4_wat`: "COSMOperce WARNING: no kekule structure found". COSMOperce does bond
    perception for the dielectric/refraction estimate, which feeds only the FINE correction
    (policy, decision 1). Provisional reading: not used at BP_TZVP, like the existing
    COSMOperce rule: **decision required**.
* **Messages for the new metals** match the existing rules: low-quality element parameters for
  Al, Au, Fe, Ni, Pb and also **Na** (COSMObase's own `na_cation_c0` raises it too, so it is a
  property of the CTD); COSMOperce for Au, Fe, Ni; molar-refraction defaults for Al, Na, Pb.
* **`library qualify` replaces the matrix with one run's evidence.** After `qualify pilot2`,
  the pilot-1 species read `unverified: probe missing` and FINE reads "benchmarks missing".
  Nothing is lost (`qualify pilot` restores them) and production uses one qualification run
  covering every species, but the matrix always reflects the last qualified run only.
* **Rankings (diagnostic, 5 media at 353.15 K, s02 and S03):** Fe robust across its two forms;
  Al and Ni not robust (the Ni dianion `ni2_4_cl` has positive transfer values, +4 to +11
  kJ/mol, while the neutral `ni2_2_cl_4_wat` is favoured in every medium).
* **Estimate:** `turbomole plan --estimate-from` is now repeatable and by default pools every
  other run with a manifest. With both pilots: 145/179 candidates in measured classes, median
  9.3 h sequential, 18.2 h with retries as observed, upper 26.9 h; proxies (34) 1.1–3.6 h.
  With 4 workers roughly 3–7 h wall time. The CN6 Cl+H₂O class (53 candidates) now has 10
  completions and dominates the cost. 39 candidates completed in the pilots would be
  recalculated, because completed jobs are not reused across runs.

### Decisions after the second pilot (2026-12-04)

* **Au: held out of production** until BIOVIA states the BP_TZVP default Au COSMO radius (added
  to the BIOVIA questions). Neither installed manual lists it: the reference manual (p. 258)
  gives optimized radii for H, B, C, N, O, F, Al, Si, P, S, Cl, Zn, Ge, As, Se, Br, Sn, I, Pb
  (our Al, Sn, Pb and organic values agree) and otherwise only the rule r_vdW × 1.17 with
  Bondi/Mantina radii; the parameter file is not readable text and COSMObase has no BP_TZVP Au
  compound. The note is now classified (`cosmo_radius_differs_from_default`) and deliberately
  has no policy entry, so Au files stay `unverified` with a named reason and the production
  gate excludes them. Au is still calculated in TURBOMOLE (23 candidates) and can be admitted
  later by re-qualification, without new quantum chemistry, if BIOVIA confirms 2.223 Å.
* **COSMOperce "no kekule structure found": `not_used_at_level` at BP_TZVP** (rule
  `perce_no_kekule_structure`), like the other COSMOperce messages.
* **No cross-run reuse** of completed jobs: the pilot candidates are recalculated in
  production (about 3–4 h of sequential time).

## Milestone 2: solvent compositions and COSMOtherm pilot (2026-12-03 to 2026-12-04) — closed

Closed on 2026-12-04: `feature/milestone-2-cosmotherm` was fast-forwarded into `main` at `ffbf847`.

### Gate summary: **passed 2026-12-04** for BP_TZVP; FINE and BP_SVP_AM1 blocked

| Gate item (spec 15, Milestone 2) | Status | Evidence |
|---|---|---|
| Milestone 1 gate | **passed** | Mixed chloride–water complexes valid at both levels (Milestone 1, "Gate run") |
| Recipes, reference media, A/B/C variants | **done** | `compositions/variants.py`; pure water at each formulation temperature; S03 A blocked |
| Native protocol registry | **done** | `definitions/cosmotherm_protocols.yaml`: manual pages, native fixtures, warning rules, benchmark tolerances |
| Builder, planner, runner, parsers | **done; checked against native output** | 190 unit tests; 8 redacted native fixtures in `tests/fixtures/cosmotherm/2026/` |
| Validation matrix | **done** | Neutral solute (wat, h2o2, mal), positive metal species (cu2, cu2_1_cl_3_wat, cu2_6_wat), negative complexes (cu2_4_cl, cu2_3_cl_1_wat, ag1_2_cl, sn4_6_cl), neutral complexes (cu2_2_cl, sn4_4_cl); dry, hydrated and peroxide-containing s02 media; shared-counterion salts; pure water reference |
| Chemical potentials, IDAC/activities, salt normalization, transfer, σ-profiles, σ-potentials | **done** | .out and .tab agree (176/176); IDAC for neutral species only (ions 0 by construction); native salt `mu(solv)` = Σ ν·Mu (56/56), per formula unit; σ-profile Σp = area |
| Reference benchmarks (spec 5.5.4) | **BP_TZVP pass; FINE fail** | wat ΔMu −5e-5, cl 0 at BP_TZVP; FINE −0.012 and +0.216 kJ/mol (fine-cavity segment differences) |
| Species probes and compatibility matrix | **done** | `library qualify pilot`: 14 BP_TZVP files validated (metals: `relative_same_species`); FINE files unverified |
| Production gate enforced | **done** | `cosmo-rs plan pilot --purpose production`: 28 BP_TZVP jobs ready; all 28 FINE jobs and the file-less `cu2_2_cl_4_wat` probes blocked; the gate is re-checked with file and CTD hashes before execution |
| Complete path input → run → TAB → table → report | **done** | `runs/_archive/pilot/reports/summary.md` |
| Blocked protocols and uncertain conventions documented | **done** | BP_SVP_AM1 (Milestone 1), BP_TZVPD_FINE (benchmarks), shared-ion salt convention stated, single-ion values marked convention dependent |

Carried into Milestone 3: compositions are provisional (100 g basis) until the wt% basis is
confirmed; the FINE mismatch questions for BIOVIA; metal rankings need robustness checks
across species forms (level sensitivity, see "First qualification result").

### First native COSMOtherm run (2026-12-04)

* `cosmo-rs check pilot` found the x86_64 executable, both CTDs (hashes as in the doctor
  diagnostics) and `COSMOtherm/DATABASE-COSMO`. It planned 56 ready jobs; the 2 blocked jobs
  are the `cu2_2_cl_4_wat` probes, which have no published file.
* `cosmo-rs run pilot --job BP_TZVP.probe.wat`: completed in 3.3 s under Rosetta. Mu(pure
  water, 298.15 K) = 15.21520 kJ/mol. No warnings. A note says the gas-phase energy is
  estimated, because there are no `.energy` files; that affects only gas-phase quantities.
* Reader fixes from this output: the .tab chemical-potential column is `mu`, not `Mu`, and a
  blank line separates a table's preamble from its header (the reader dropped the preamble).
  Tables are now matched to mixtures by their `job N` number.
* Added checks: `job_status.xml` (COSMOtherm's own completion file) must report every section
  `finished`, and the .out file must name the planned CTD. σ-profiles are extracted to
  `sigma_profiles.csv`, with Σ p(s) checked against the molecular area.
* The calculation fingerprint no longer includes the registry hash; the rendered input
  already captures everything the registry contributes. This changed every COSMOtherm
  fingerprint once, so `cosmo-rs prepare` must be run again. The water probe then reruns
  (3 s).
* `BP_TZVP_26.ctd` calls itself `BP_TZVP_25.ctd` in its header line. This is noted only;
  there is nothing to fix on our side.

### BP_TZVP pilot set (2026-12-04)

All 28 BP_TZVP jobs completed in 69 s in total: 14 probes, 2 benchmarks, and 4 each of the
affinity, gamma and salt jobs (media: s02 reported, A, B, water at 353.15 K). Seven native jobs
are archived as redacted fixtures in `tests/fixtures/cosmotherm/2026/`.

* **Level check:** COSMOtherm accepted all 14 published project files under
  `BP_TZVP_26.ctd`, with no error 35 or 44.
* **Benchmarks against COSMObase:** project water vs `h2o_c0` gives Mu(298.15 K) of
  15.21520 vs 15.21525 kJ/mol, with identical area and volume and E_COSMO within
  0.0012 kJ/mol. Project chloride vs `cl_anion_c0` gives −23.79477 kJ/mol for both. This is
  strong protocol-equivalence evidence for H, O and Cl at BP_TZVP. Both pass the agreed
  tolerances (see "Open decisions", item 2).
* **Activity coefficients:** ions print ln γ = 0 (reference: infinite dilution), as the manual
  says. Neutral values are real, e.g. ln γ(mal) = −3.24 and ln γ(cu2_2_cl) = 4.33 in s02.
* **Native salt screening:** `mu(solv)` equals Σ ν_i Mu_i from the affinity job of the same
  medium to within 1e-5 kJ/mol. A shared solvent ion (Cl⁻ or Ch⁺ in the DES) enters at its
  finite-x pseudo-chemical potential, without RT ln x. This settles the spec 9.3 comparison
  of native and reconstructed descriptors, which agree under that convention. The table notes
  "Correction for solvent as part of solute salt applied"; this changes only log10(x_solub).
  log10(x_solub) = 0 means miscible (e.g. CuCl₂ from bare Cu²⁺).
* **Planner bug, fixed:** a one-component "salt" (`salt_cu2_2_cl`, `salt_sn4_4_cl`) makes
  COSMOtherm ignore the salt option and compute a plain solubility of every compound with a
  QSPR ΔG_fus. The jobs still completed. The planner no longer writes such lines; the neutral
  complex's descriptor is its own Mu. The validator now rejects the fallback.
* **Table reader bug, fixed:** a preamble line (`Settings  job 1 : T= …`) could be taken for a
  header/data pair when two consecutive lines had the same token count. Preamble lines are now
  always titles.
* **Native messages** are classified by rules in the registry (`warnings:`) and written to
  `native_messages.csv`. Unclassified messages are flagged for review:

  | Message | Species | Provisional reading |
  |---|---|---|
  | `Elements with low quality parametrization detected` | every Cu, Ag and Sn species | COSMO-RS element parameters (vdW, radius) are guesses: **decision required** |
  | `COSMOperce WARNING: element unknown or not parameterized` | every Cu and Ag species | dielectric/refraction estimate; enters the FINE residual-dielectric correction: **decision required** |
  | `single atom molecule has wrong charge` | bare Cu²⁺ | same estimate for a +2 atom: **decision required** |
  | `Molar refraction: Unparameterized elements treated by defaults` | Sn species | refraction estimate (FINE): **decision required** |
  | gas-phase energy estimated, pure-ion reference mixtures not neutral, salt ΔG_fus input ignored, density estimate, conformer note, fractions normalized | various | harmless for the planned modes |

### Full pilot, both levels (2026-12-04)

All 56 jobs completed (28 BP_TZVP, 28 BP_TZVPD_FINE). Mu is cross-checked between .out and .tab
for all 176 rows, and salt `mu(solv)` agrees with the reconstruction for all 56 salt rows.

* **The FINE benchmarks fail on Mu**, although the surfaces agree:
  * water: Mu 15.71027 (project) vs 15.72254 kJ/mol (COSMObase), Δ = −0.0123 kJ/mol;
  * chloride: Mu 33.87194 vs 33.65604 kJ/mol, Δ = +0.216 kJ/mol.

  In both cases area, volume and σ-profile agree (L1 ≤ 0.2% of the area), and E_COSMO+dE
  differs by less than 0.001 kJ/mol. For water, COSMObase supplies a gas-phase energy in the
  COSMO file, while ours is estimated (E_gas differs by 1.03 kJ/mol), and H_glt differs. For
  chloride both gas energies are estimated and identical, yet Mu differs by 0.22 kJ/mol. The
  cause is therefore in the COSMO files beyond the printed summary. The files have to be
  compared directly. **FINE is not qualified** until this is explained.
* **The metal warnings are identical at both levels.** "Low quality parametrization" appears
  for all nine Cu, Ag and Sn species, the COSMOperce warnings for Cu and Ag, and the refraction
  defaults for Sn. They are not specific to BP_TZVP.
* **FINE-only messages.** The residual-dielectric correction needs a dielectric constant.
  COSMOtherm uses a default for every ion, including the solvent ions Ch⁺ and Cl⁻, and its
  estimate fails for neutral `cu2_2_cl`. COSMOtherm also warns that FINE σ-potentials exclude
  vdW and advises TZVP potentials, so FINE potentials are flagged in `sigma_potentials.csv`.
* "Crystal solvent correction could not be applied" (one salt line in the dry medium at
  BP_TZVP) affects only log10(x_solub).

### FINE benchmark mismatch: file comparison (2026-12-04)

The COSMObase files for water and chloride (BP-TZVP-COSMO and BP-TZVPD-FINE) were copied to
`runs/cosmobase-ref/` (archived 2026-12-07: `runs/_archive/cosmobase-ref/`), which is git-ignored because the files are licensed. They were compared
section by section with the project files:

* **Headers and energies are identical in practice.** `$info`, `$cosmo` and `$cosmo_data` have
  the same settings (FINE: `cav. vers.:fine 1.0`, dx 0.300, 2118 base-grid points, 162
  segments for Cl). The total energies agree to 4e-7 a.u.
* **The COSMObase files carry extra sections.** Each has a `$BASE …` signature line. The FINE
  water file and the TZVP files also have a `$gas_phase` single-point energy, and TZVP
  chloride has a `$cosmo_info` block. The project files have none of these, by design.
* **Segments at BP_TZVP:** chloride is identical to the reference (positions within 3e-7 a.u.,
  σ within 5e-4). Water is the same surface in a different orientation. Mu agrees to 5e-5
  kJ/mol.
* **Segments at FINE:** the chloride segment positions differ by up to 0.1 bohr and the
  segment σ by up to 4.5e-4 e/Å², although the atom sits at the origin in both files. The
  fine-grid cavity was therefore discretized differently. The binned σ-profiles still agree
  (L1 0.02% of the area), but FINE Mu is evidently sensitive to segment-level detail:
  +0.216 kJ/mol for Cl⁻. For water, the different gas-phase energy treatment adds to this
  (H_glt differs; Δ −0.012 kJ/mol).
* **Probable cause:** COSMObase FINE was generated with a different TURBOMOLE build of the
  fine cavity than TmoleX 2026. Two alternatives can't be ruled out without vendor
  information or modifying vendor files, which is not done: COSMOtherm may treat
  `$BASE`-signed files differently, or the gas-phase information may matter more at FINE.

**Status: BP_TZVP is protocol-equivalent to COSMObase within the agreed tolerances. FINE is
not, so BP_TZVPD_FINE stays unqualified** and remains diagnostic and opt-in (spec 3.4, 5.5.1).
Questions for BIOVIA support: which TURBOMOLE version generated COSMObase 2026 BP-TZVPD-FINE;
whether `$BASE`-signed files are treated differently; whether FINE needs XYZ `.energy` files
for ions to reproduce COSMObase. Added 2026-12-04 (pilot2): which COSMO radius
`BP_TZVP_26.ctd` expects for Au, given that TmoleX/`radii.cosmo` writes 2.223 Å and COSMOtherm
notes that this differs from its default (the manual lists no Au value).

### Open decisions (need the user)

1. **Metal qualification: decided 2026-12-04, option (b).** Metal species are validated at
   BP_TZVP for **relative same-species screening only**: the same species compared across
   media at one level (solvent rankings, transfer). They are never used to compare different
   metals or species, and every result carries `validity_scope = relative_same_species`. The
   COSMOperce and refraction messages are treated as `not_used_at_level` at BP_TZVP, because
   the manual (p. 264, fn. 87) says the epsilon/refraction estimate feeds only the FINE
   residual-dielectric correction. FINE stays unqualified (benchmarks fail). The decision is
   recorded in `src/pcb_leaching/definitions/qualification_policy.yaml`.
2. **Benchmark tolerances: decided 2026-12-04.** For protocol equivalence with COSMObase
   (same species, project vs reference file, same level and conditions): |ΔMu| ≤ 0.01 kJ/mol,
   relative area and volume difference ≤ 0.5%, and σ-profile L1 difference ≤ 1% of the area.
   They are in the registry (`benchmark_tolerances`). `benchmarks.csv` now carries a verdict
   per species and level. The observed differences are ≤ 5e-5 kJ/mol, 0 and 0.

### Qualification, compatibility matrix and report (2026-12-04)

* `pcb-leaching library qualify RUN` reads completed native jobs and checks, in order: the
  level's benchmarks pass the registry tolerances; the species' probe ran on this exact file;
  no error or unclassified message names the species; every decision-requiring message is
  covered by the policy. Property modes follow: IDAC and activity for neutral species only,
  native salt screening for charged metal species only.
* The matrix goes to `library/compatibility/compatibility.csv` (one row per species, level
  and mode) and `compatibility.json` (git-ignored, like the COSMO files). `library_readiness`
  reports `validated` only while the file's SHA-256 equals the qualified hash. The planner
  also treats a validated file as stale if the CTD hash has changed.
* Extraction rows carry `validity_scope` (`full` / `relative_same_species`).
* `pcb-leaching report RUN` writes `runs/RUN/reports/summary.md` from the extracted data. It
  contains the job counts, the compatibility matrix, the benchmark verdicts, same-species
  transfer tables, salt transfer, water/H₂O₂ effects, native messages and limitations.
* Deviation: spec 12 describes `library qualify` as executing the benchmarks. Here they are
  ordinary `cosmo-rs run` jobs (probe and benchmark kinds), and `qualify` only evaluates the
  evidence, so qualification never starts a licensed program by itself.

### First qualification result (2026-12-04)

`library qualify pilot` qualified BP_TZVP: both benchmarks pass. It validated all 14 BP_TZVP
files: wat, h2o2, mal, ch and cl with full scope, and the 9 Cu, Ag and Sn species with scope
`relative_same_species`. IDAC and activity are validated for neutral species only, salt
screening for charged metal species only. Every BP_TZVPD_FINE file stays `unverified` (level
not qualified).

**Level sensitivity of metal transfer values** (diagnostic, s02 reported vs water at
353.15 K): BP_TZVP and FINE often disagree in magnitude and sometimes in sign. Examples:
`cu2_4_cl` +6.2 (TZVP) vs −26.4 (FINE) kJ/mol; `cu2_6_wat` −19.8 vs +18.7;
`cu2_1_cl_3_wat` −10.4 vs +4.8. Chloride and H₂O₂ trends are closer. This is consistent with
COSMOtherm's warnings: FINE uses default dielectric constants for all ions, and the metal
element parameters are guesses at both levels. It supports the restricted scope for metals.
It also means that solvent rankings for metal species must be checked for robustness across
species forms (spec 13.2), and that level comparisons (spec 13.3) are informative only once
FINE is qualified.

### Sources read for this milestone

* `COSMOtherm2026/documentation/COSMOtherm_Manual.pdf` (390 pages, dated 2025-10-10): Sections
  1.2, 2.1–2.3.4, 2.3.18, 3.2–3.3, 4, 4.1, 5.1–5.2 and 5.9.
* The vendor example inputs (184 `.inp` files in `EXAMPLES-GUI` and `EXAMPLES-COMMANDLINE`).
  No example ships with output files, so there is no native .out/.tab reference yet.
* Not accessible in this session: `COSMOtherm/DATABASE-COSMO`, `CTDATA-FILES` (contents) and
  `~/COSMOthermProject`. The planner looks for COSMObase files at run time on the Mac.

### Findings

1. **Mu is a pseudo-chemical potential** (μ − RT ln x). It is finite at infinite dilution,
   which settles the spec 8.2 affinity question. For one species, level and temperature,
   Mu(DES) − Mu(water) is the mole-fraction transfer quantity, and E_COSMO cancels.
2. **An ionic IDAC is 1 by construction**, because its reference is infinite dilution in the
   solvent. IDAC is meaningful for neutral solutes only.
3. **Native salt screening uses the pure liquid salt as reference and ΔG_fus = 0 by default.**
   The native number is then a per-ion transfer from the molten stoichiometric salt, not a
   solubility. For a counterion that is also a solvent component (Cl⁻, Ch⁺ in the DES),
   COSMOtherm switches to an equilibrium treatment. This is exactly the spec 9.3
   shared-counterion question and must be examined in the first native output.
4. **COSMOtherm checks the QM level of each file against the CTD (error 35)** and would only
   skip the check with `awps`. This is a native first line of the compatibility gate; the
   builder never emits `awps` or `IGNORE_CHARGE`.
5. **Unknown keywords are silently ignored.** The builder therefore refuses every keyword that
   is not in the registry.
6. **Metal parameters:** van der Waals parameters are optimized only for H, C, N, O, F, S, Cl,
   Br and I. Metals use "reasonable guesses". Together with the "some guess" COSMO radii of
   Cu, Ag and Sn (Milestone 1), this makes the native warnings for the metal probes the key
   qualification evidence.
7. **Gas-phase `.energy` files are not needed** for affinity, activity, salt or σ modes. They
   are needed only for vapour-pressure and solvation-energy properties, which are not planned.

### Design decisions and deviations

* **`purpose` in the run config** (`production` | `qualification`). The pilot is a
  qualification run. Unverified files are allowed there, but every row of every dataset has
  `scope=diagnostic`. A production run admits only `validated` files. The gate is checked at
  planning and again immediately before each start, including the file hashes.
* **One job per (level, medium, kind)** plus one probe per species. This balances overhead
  against failure isolation: a species whose probe fails for a file-specific reason is left
  out of the medium jobs at the next `prepare`, instead of failing all of them.
* **Chemical potentials are read from .out and cross-checked against .tab.** Until a native
  .tab has been seen, the .out lines (manual Example 4-2) are the primary source. A
  disagreement fails `cosmo-rs extract`.
* **Reconstructed salt descriptors are not computed yet.** In the DES every salt shares an ion
  with the solvent, and the convention is unresolved (finding 3). Neutral complexes are
  covered by the single-species transfer.
* **`cosmobase_directory`** was added to the software config. By default it is the
  `DATABASE-COSMO` directory next to `BIN-LINUX`.
* **No `library qualify`/`library compatibility` command yet.** Their pass/fail criteria
  (tolerances, the warning policy) must be set against the first native numbers, not invented
  in advance. Commands are added only when they work.

### Commands to run on the reference Mac

The Milestone 1 gate is closed (2026-12-04). For reference, it was closed with these commands:

```bash
cd "$HOME/Projects/pcb-leaching"
uv sync --locked
uv run pcb-leaching turbomole prepare pilot
uv run pcb-leaching turbomole run pilot --workers 4 --timeout-minutes 240
uv run pcb-leaching turbomole collect pilot
uv run pcb-leaching library readiness
```

Then the first native COSMOtherm jobs. Start with water alone, to see whether the executable
starts under Rosetta and the license is accepted:

```bash
uv run pcb-leaching cosmo-rs check pilot          # static: executable format, CTDs, COSMObase
uv run pcb-leaching cosmo-rs prepare pilot
uv run pcb-leaching cosmo-rs run pilot --job BP_TZVP.probe.wat
# If it reports rosetta_required: softwareupdate --install-rosetta  (your decision)
uv run pcb-leaching cosmo-rs run pilot --level BP_TZVP --workers 2
uv run pcb-leaching cosmo-rs extract pilot
uv run pcb-leaching status pilot
```

Keep `runs/_archive/pilot/cosmo-rs/jobs/*/attempts/*` (job.inp, job.out, job.tab, job.prf, job.pot). They
become the native fixtures (license lines redacted) for the parsers and the qualification
criteria.

## Milestone 1: library and TURBOMOLE pilot (2026-12-03) — closed 2026-12-04

### Gate summary

| Gate item | Status | Evidence |
|---|---|---|
| Species metadata, collections | **done** (M0) | 126 species, static validation 0 errors |
| Starting structures | **done** | `library build`: 105 species, 135 seed geometries, 186 candidates (geometry × multiplicity). The 21 optional organic chelates are blocked (no chelate seed generator yet). All 17 molecular seeds reproduce their composition and bond graph |
| TURBOMOLE protocol | **reproduced from native evidence** | Vendor TmoleX 2026 templates plus 126 native job directories harvested from the reference TmoleX project. The generated `control` matches **57/57** comparable native reference controls (`turbomole verify-inputs`) |
| Native input preparation, execution, validation | **implemented; first native pilot run** | plan → prepare → run (attempts, manifest, timeouts, in-run retries with SCF rescue and geometry restart, dependencies) → validate → collect/publish/withdraw. 147 unit tests (fake TURBOMOLE) |
| COSMO library publication | **implemented** | `library/cosmo/<LEVEL>/<species>.cosmo` plus manifest with full provenance; readiness `unverified` |
| Native pilot run | **done; gate passed 2026-12-04** | 44 jobs: 34 valid, 5 invalid, 5 blocked. The failures are the four `cu2_2_cl_4_wat` candidates (a documented failure case) and the linear `cu2_2_cl` seed (SCF; not needed, because the bent seed relaxes to linear). 14 species published at both levels. First run (2026-12-03, 25/36 valid) archived in `runs/_archive/2026-12-03_pilot-first-run/` |
| Evidence for H, C, N, O, Cl, Na | **available** | From the verified installed basis library (`turbomole verify-library`); water, H₂O₂, choline, malonic acid and Cl⁻ ran natively |
| BP_SVP_AM1 | **blocked** | reasons in `calculation-protocols.md` |

The gate ("representative valid files per tested species class") passed on 2026-12-04: every
tested class now has a valid file, including the mixed chloride–water class. All published files
stay `unverified` until COSMOtherm qualification (Milestone 2).

### Gate run (2026-12-04, reference Mac, branch `feature/milestone-2-cosmotherm`)

* `turbomole prepare pilot`: 44 stage jobs, of which 26 were reused unchanged and 18 were new
  (the two mixed complexes and their FINE single points, plus the previously failed `cu2_2_cl_4_wat` and linear `cu2_2_cl` jobs).
* The run with 4 workers took 6 min 41 s for 13 jobs: 8 completed and 5 blocked. A
  `--retry-failed` run (about 20 min; the first attempt was interrupted with Ctrl-C and
  recorded as interrupted) did not change the `cu2_2_cl_4_wat` result.
* **`cu2_1_cl_3_wat` [CuCl(H₂O)₃]⁺:** published as `sqpl_m2`. The near-square-planar
  geometry has trans angles of 179° and 173°, Cu–Cl 2.23 Å and Cu–O 2.00–2.01 Å. The `dtd` seed
  also relaxed to square planar, 1.9 kJ/mol higher (TZVP) and 1.8 kJ/mol higher (FINE); this
  is a different local minimum, most likely a different water orientation.
* **`cu2_3_cl_1_wat` [CuCl₃(H₂O)]⁻:** published as `sqpl_m2`. Both seeds reached the same
  structure (ΔE 0.0 kJ/mol), a flattened tetrahedron with trans angles of 155° and 155°,
  Cu–Cl 2.26–2.29 Å and Cu–O 2.07 Å. This is the geometry expected for Cu(II) between Td and
  D4h. The validator labels it `hemi4` ("coordination polyhedron changed ... to hemi4"); that
  label is a classifier limitation (no flattened-tetrahedron template), not a ligand loss.
  Composition and donor count are retained. Adding a flattened-tetrahedral reference to the
  classifier is a follow-up.
* **`cu2_2_cl_4_wat`:** unchanged. One water dissociates (3.8–4.0 Å) or the SCF fails, so
  there is still no stable six-coordinate minimum at BP/def-TZVP COSMO. Expect the same for
  `cu2_1_cl_5_wat` in the Milestone 3 coverage plan.
* `library readiness` lists metal_chloride_water_complexes `unverified=2` at both levels.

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

### First native pilot (2026-12-03, 21:13–22:07 CET) and fixes

Valid at BP_TZVP and BP_TZVPD_FINE: wat, h2o2, ch, mal, cl, ag1_2_cl, cu2_2_cl (bent),
cu2_4_cl (dtd, sqpl), cu2_6_wat, sn4_4_cl, sn4_6_cl; cu2 at FINE. Not valid:

* `cu2` TZVP, `cu2_2_cl` linear, `cu2_2_cl_4_wat` trans-2ax: SCF not converged, no retry run.
* `cu2_2_cl_4_wat` cis-0ax, cis-1ax, trans-0ax: jobex stopped at its 200-cycle limit while the
  gradient oscillated around the 1e-3 threshold (0.93–1.15e-3); energy changes ~1e-5 Eh. The
  water ligands make the surface flat; the structures are close to converged.

Bugs found and fixed:

1. **jobex SCF failures were labelled `process_failed`.** jobex exits 1 when it quits on a
   non-converged SCF, and the exit status was checked first, so the SCF rescue ladder never
   applied. The validator now reports `scf_failed` first (also reading `GEO_OPT_FAILED`).
   Checked against the native `cu2_2_cl` linear attempt.
2. **No retry within a run.** Retries needed `--retry-failed` in a second run. `run` now
   retries SCF, electronic-state and geometry-convergence failures automatically
   (`--auto-retry`, default on); `--max-attempts` defaults to 3 (one plain attempt plus the
   two rescue steps).
3. **Geometry retries restarted from the seed.** A retry after `geometry_not_converged` or an
   interruption now continues from the attempt's last `coord` if it is complete (`$end`) and has
   the same atoms in the same order. Control file, convergence criteria and cycle limit are
   unchanged; the restart point is recorded (`restart_from`, with hash). Checked against the
   native mixed-complex attempt.
4. **Interrupted attempts used up the attempt budget.** They no longer count.
5. **Dependents were blocked while their dependency was being retried,** and jobs blocked at run
   time stayed blocked until the next `prepare`. Dependents now wait, and runtime-blocked jobs
   are reconsidered on the next `run`.
6. **`collect` kept entries the run no longer backs** (fail-closed violation). After the run
   directory had been rebuilt, `BP_TZVP/cu2` stayed published from a deleted attempt although
   the current job was `invalid_output`. `collect` now withdraws entries published from the
   same run that no valid job supports: files move to `library/cosmo/<LEVEL>/withdrawn/` and
   the entry to the manifest's `withdrawn` list with the reason. Entries from other runs and
   species outside the selection are not touched. An entry counts as `unchanged` only if its
   bytes and its source attempt both match.

The registry comment on the rescue ladder changed, so the registry hash and every job
fingerprint changed; the archived run is not reused.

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

Optional: running the vendor template `COSMO-BP-TZVPD-FINE` in TmoleX on water, chloride,
choline and Na⁺ gives native reference controls for organic species (spec 5.5.2); it is no
longer needed for basis evidence.

Then run the pilot (this starts TURBOMOLE). Do not delete a run directory that has published
library entries; `collect` withdraws entries it no longer backs.

```bash
uv run pcb-leaching turbomole prepare pilot
uv run pcb-leaching turbomole run pilot --species cu2 --level BP_TZVP --workers 1   # smoke test
uv run pcb-leaching turbomole run pilot --workers 2 --timeout-minutes 240
uv run pcb-leaching status pilot
uv run pcb-leaching turbomole run pilot --retry-failed   # only if jobs remain failed/interrupted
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
