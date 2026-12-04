# Initial screening: production plan (Milestone 3)

Status 2026-12-04. Nothing in this plan has been started; production needs an explicit go
(spec 15, Milestone 3). Commands that only plan, check, extract or report never start a
licensed program.

## Scope

* **Level: BP_TZVP only.** BP_TZVPD_FINE is unqualified (COSMObase benchmark mismatch, see
  development notes) and blocked by the gate; BP_SVP_AM1 is blocked (TURBOMOLE-only AM1 step).
  Reports state the qualified level on their first lines.
* **Species:** 98 (`configs/initial-screening.yaml`): 11 solvent components, `hmal` for the
  S03 neutralization scenario, and 86 metal species of the four core collections. 179
  candidates (geometry × multiplicity), one TURBOMOLE job each. Optional organic chelates are
  not selected.

  | Collection | Candidates |
  |---|---:|
  | metal_chloride_water_complexes | 72 |
  | metal_chloride_complexes | 61 |
  | hydrated_metal_ions | 22 |
  | bare_metal_ions | 12 |
  | solvent_components (+ hmal) | 12 |

  By metal: Fe 62, Au 23, Cu 20, Sn 20, Ni 14, Pb 11, Al 9, Ag 8.
* **Validity of metal results:** relative same-species comparisons only (qualification
  policy, option b). Solvent rankings are reported per species form; a metal-level ranking is
  reported only where the ranking is robust across forms (below).

## Media

The wt% basis was confirmed on 2026-12-04 (100 g total mixture, pure H₂O₂, no separate carrier
water; `total_mass_100g` in `formulations.yaml`). S03 uses the selected
`neutralization_zwitterion` hypothesis, which stays labelled provisional.

| Medium | Temperature | Status |
|---|---|---|
| s01_oxa, s02_mal: reported (C) and B_water | 353.15 K | confirmed |
| s04_for: reported (C) and B_water | 333.15 K | confirmed |
| s01_oxa, s02_mal, s04_for: A_dry | 353.15 / 333.15 K | reported (no mass basis needed) |
| s03_mal_gly_naoh: reported and B_water | 353.15 K | provisional (selected hypothesis) |
| s03_mal_gly_naoh: A_dry | 353.15 K | not defined (additive chemistry) |
| pure water references | 333.15, 353.15 K | reported |

13 usable media (11 at 353.15 K, 2 at 333.15 K). S04 is never ranked together with S01–S03
(different temperature). The S01 hydrate-water discrepancy (40.51 vs 40.58 wt%) is kept as a
warning; the recipe is not adjusted.

## Native jobs

**TURBOMOLE (BP_TZVP stage `tzvp_cosmo`):** 179 jobs; one is unsupported (bare Sn(IV): the
def-ecp core of 46 electrons leaves no valence electrons; documented in Milestone 1).

**COSMOtherm:** the production gate admits only validated files, so qualification is a
separate run, `configs/initial-screening-qualification.yaml` (same species and media,
`purpose: qualification`, all results diagnostic): 98 probes, the COSMObase benchmarks and the
medium jobs, about 145 jobs. `library qualify` then validates the files, and the production
run repeats the probes on the validated files plus one affinity, one activity-coefficient and
one salt-screening job per usable medium (3 × 13 = 39). The pilot ran 56 jobs in about
2 minutes, so COSMOtherm cost is negligible either way. A unit test keeps the species and
media of the two configurations identical.

## Cost estimate (from both pilots, not from theory)

`pcb-leaching turbomole plan initial-screening` prints this estimate from the measured
attempts of every other run (pilot and pilot2). Candidates are grouped by a definition-based
class (monatomic; molecule by atom count; metal complex by coordination number and ligand
set). Times are wall time of one job on the reference Mac.

| Class | Candidates | Pilot ok/failed | Last attempt, median (range) |
|---|---:|---|---|
| metal CN6 Cl+H₂O | 53 | 10/4 | 8.1 min (14 s – 26 min); the 4 failures are Cu(II) |
| metal CN2 Cl | 20 | 3/1 | 11 s (6–32 s) |
| metal CN4 Cl | 19 | 11/2 | 20 s (9 s – 2.7 min) |
| metal CN3 Cl | 16 | — | proxy CN2 Cl |
| metal CN4 Cl+H₂O | 16 | 4/0 | 4.5 min (1.8–6.5 min) |
| monatomic | 14 | 4/0 | < 1 s |
| metal CN6 H₂O | 12 | 1/0 | 1.9 min |
| molecules | 10 | 10/0 | 3 s – 17 min (choline) |
| other small metal classes | 19 | 1/0 | proxies |

* Measured classes (145 candidates): median 9.3 h sequential, **18.2 h with retries as
  observed**, upper 26.9 h. Proxy classes (34): 1.1–3.6 h.
* With 4 workers: roughly 3–7 h wall time, if jobs do not compete for cores.
* The six-coordinate mixed chloride–water class dominates; Fe(III) candidates (three spin
  states, fac/mer) are the slowest (up to 26 min per attempt).
* 39 candidates were already completed in the pilots. They are recalculated, because completed
  jobs are not reused across runs (about 3–4 h of the sequential total).

## Readiness gaps after the second pilot

1. **Au cavity radius: held.** Au COSMO files use the TURBOMOLE vendor radius 2.223 Å; the
   BP_TZVP CTD's default Au radius differs and is not documented. User decision 2026-12-04:
   Au species (23 candidates) are calculated but held out of production until BIOVIA answers;
   re-qualification can admit them later without new TURBOMOLE jobs.
2. **COSMOperce "no kekule structure found": resolved**, `not_used_at_level` at BP_TZVP
   (user decision 2026-12-04).
3. Six-coordinate mixed complexes: **resolved** for Al, Fe and Ni; Cu(II) remains at risk.
4. New metals through COSMOtherm: **done** for Al, Au, Fe, Ni, Pb; their messages match the
   existing rules apart from items 1 and 2.

## Decisions (2026-12-04)

1. **Composition basis: confirmed** by the user (100 g total-mass basis as above).
2. **S03 scenario: `neutralization_zwitterion`**, `hmal` added to the species.
   `neutralization_neutral_glycine` remains available for a later sensitivity run.
3. **Second pilot: approved and run** (`configs/pilot2.yaml`, below). Production still needs
   a separate go-ahead.
4. **Au held, COSMOperce message accepted, no cross-run reuse** (after pilot2; see
   "Readiness gaps").

## Second pilot (`pilot2`): run 2026-12-04

Results: development notes, "Second pilot results". BP_TZVP only, `purpose: qualification`, 16 species and 29 candidates:

* medium constituents for s02 and S03: `wat`, `h2o2`, `mal`, `ch`, `cl`, `hmal`, `glyzw`, `na`
  (`hmal`, `glyzw` and `na` are new);
* one chloride complex for each metal not yet run through COSMOtherm: `al3_4_cl`, `au3_4_cl`,
  `fe3_4_cl`, `ni2_4_cl`, `pb2_2_cl`;
* six-coordinate mixed complexes of metals other than Cu: `ni2_2_cl_4_wat`, `fe3_3_cl_3_wat`,
  `al3_2_cl_4_wat` (10 candidates: cis/trans, fac/mer, three Fe(III) spin states).

It answered: the CN6 class converges for Al, Fe and Ni (1–26 min per attempt); the new metals
raise the known messages plus two new ones (Au radius, COSMOperce kekule); the S03 ions
`hmal`, `glyzw` and `na` validate, and Na passes its COSMObase benchmark.

```bash
uv run pcb-leaching turbomole plan pilot2
uv run pcb-leaching turbomole prepare pilot2
uv run pcb-leaching turbomole run pilot2 --workers 4
uv run pcb-leaching turbomole collect pilot2
uv run pcb-leaching cosmo-rs prepare pilot2
uv run pcb-leaching cosmo-rs run pilot2
uv run pcb-leaching cosmo-rs extract pilot2
uv run pcb-leaching library qualify pilot2
uv run pcb-leaching report pilot2
```

## Recommended order

1. Production go-ahead (both readiness gaps are settled; Au is held).
2. Full TURBOMOLE run, cheap collections first (`--collection solvent_components`,
   `bare_metal_ions`, `metal_chloride_complexes`, `hydrated_metal_ions`), then
   `metal_chloride_water_complexes`. Completed jobs are kept, so each call runs only what is
   missing.
3. `turbomole collect`, then the qualification run (`cosmo-rs` on
   `initial-screening-qualification`) and `library qualify initial-screening-qualification`.
4. Production COSMOtherm run, `cosmo-rs extract` and `report`. The report includes the
   robustness of solvent rankings across species forms per metal (`ranking_verdicts.csv`).

The Cu(II) CN6 mixed complexes (`cu2_2_cl_4_wat`, `cu2_1_cl_5_wat`) are likely to lose an
axial water again; per spec 4.5 they are then recorded as an invalid intended structure, not
forced. Cu results then rest on the bare ion, the chloride complexes, the aqua ions and the
four-coordinate mixed complexes.

## Commands

```bash
uv run pcb-leaching turbomole plan initial-screening          # plan, media check, estimate
uv run pcb-leaching turbomole prepare initial-screening
uv run pcb-leaching turbomole run initial-screening --collection solvent_components
# ... further collections as above
uv run pcb-leaching turbomole collect initial-screening
uv run pcb-leaching cosmo-rs prepare initial-screening-qualification
uv run pcb-leaching cosmo-rs run initial-screening-qualification
uv run pcb-leaching library qualify initial-screening-qualification
uv run pcb-leaching cosmo-rs plan initial-screening             # gate check, dry
uv run pcb-leaching cosmo-rs prepare initial-screening
uv run pcb-leaching cosmo-rs run initial-screening
uv run pcb-leaching cosmo-rs extract initial-screening
uv run pcb-leaching report initial-screening
```
