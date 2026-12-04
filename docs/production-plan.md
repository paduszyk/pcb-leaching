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

## Cost estimate (from the pilot, not from theory)

`pcb-leaching turbomole plan initial-screening` now prints this estimate from the measured
attempts in `runs/pilot/manifest.sqlite`. Candidates are grouped by a definition-based class
(monatomic; molecule by atom count; metal complex by coordination number and ligand set).
Times are sequential wall time of one job on the reference Mac.

| Class | Candidates | Pilot ok/failed | Pilot median (range) |
|---|---:|---|---|
| metal CN6 Cl+H₂O | 53 | 0/4 | **none completed** (4 Cu jobs, 2.6 h spent) |
| metal CN2 Cl | 20 | 2/1 | 19 s (6–32 s) |
| metal CN4 Cl | 19 | 3/0 | 17 s (14–34 s) |
| metal CN3 Cl | 16 | — | proxy CN2 Cl |
| metal CN4 Cl+H₂O | 16 | 4/0 | 4.5 min (1.8–6.5 min) |
| monatomic | 14 | 2/0 | < 1 s |
| metal CN6 H₂O | 12 | 1/0 | 1.9 min |
| metal CN4 H₂O | 7 | — | proxy CN4 Cl+H₂O |
| molecules | 9 | 4/0 | 3 s – 13 min (choline) |
| other small metal classes | 12 | 1/0 | proxies |

* Measured classes (91 candidates): median 2.1 h, upper 2.8 h; with 4 workers about
  30–45 min if jobs do not compete for cores.
* Proxy classes (34 candidates, nearest measured class by atom count): median 45 min, upper
  66 min.
* **Not estimable: the 53 six-coordinate mixed chloride–water candidates.** Every pilot
  attempt of this class (Cu(II), `cu2_2_cl_4_wat`) failed after 10–25 min with an axial water
  leaving. Their cost and success rate for Fe, Ni, Al, Sn and Pb are unknown; this class is
  the main cost and schedule risk of the run.

So, excluding the CN6 mixed class, the TURBOMOLE part is about 3–4 CPU hours. The CN6 mixed
class could add many hours if it behaves like the Cu pilot (several retries of ~20 min each).

## Readiness gaps found while planning

1. **Not yet run through COSMOtherm: Al, Au, Fe, Ni, Pb.** The qualification policy covers the
   native messages seen for Cu, Ag and Sn. New metals can raise messages the policy does not
   classify, and an unclassified message blocks qualification. The basis sets, ECPs and COSMO
   radii for all eight metals are verified (`library-verification.json`).
2. **Six-coordinate mixed complexes** (above): no completed example in any metal.
3. Solvent components were missing from the run configuration (fixed). The TURBOMOLE plan now
   checks that every constituent of every selected medium is in the species selection and
   names the media that would be blocked otherwise.

## Decisions (2026-12-04)

1. **Composition basis: confirmed** by the user (100 g total-mass basis as above).
2. **S03 scenario: `neutralization_zwitterion`**, `hmal` added to the species.
   `neutralization_neutral_glycine` remains available for a later sensitivity run.
3. **Second pilot: approved** (`configs/pilot2.yaml`, below). Production still needs a
   separate go-ahead after it.

## Second pilot (`pilot2`)

BP_TZVP only, `purpose: qualification`, 16 species and 29 candidates:

* medium constituents for s02 and S03: `wat`, `h2o2`, `mal`, `ch`, `cl`, `hmal`, `glyzw`, `na`
  (`hmal`, `glyzw` and `na` are new);
* one chloride complex for each metal not yet run through COSMOtherm: `al3_4_cl`, `au3_4_cl`,
  `fe3_4_cl`, `ni2_4_cl`, `pb2_2_cl`;
* six-coordinate mixed complexes of metals other than Cu: `ni2_2_cl_4_wat`, `fe3_3_cl_3_wat`,
  `al3_2_cl_4_wat` (10 candidates: cis/trans, fac/mer, three Fe(III) spin states).

Estimate: 19 candidates of measured classes take about 20 min sequentially; the 10 CN6
candidates are unknown (about 20 min per attempt for Cu in pilot 1, so a few CPU hours in the
worst case, about 1 h with 4 workers). COSMOtherm: 16 probes, 3 benchmarks and 3 jobs for each
of 7 media, minutes.

What it decides: whether the CN6 class converges for Fe, Ni and Al and how long it takes
(this sets the production estimate); which native messages the new metals produce (the
qualification policy may need new rules, which are a user decision); whether the S03 ions
behave.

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

1. The second pilot (above). Then re-run `turbomole plan initial-screening`: the estimate
   picks up pilot2 with `--estimate-from pilot2`.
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
