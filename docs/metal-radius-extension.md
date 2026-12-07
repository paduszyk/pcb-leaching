# Metal radii: production amendment and sensitivity study

## Production metal radii (amendment to spec 5.5, user decision 2026-12-07)

This replaces decisions 1 and 4 of 2026-12-05 (literature radii only as a diagnostic
exception; production keeps the vendor radii). Plan: "Plan: production metal COSMO radii
(Grabda practice)", approved by the user on 2026-12-07.

- **Rule (Grabda et al. 2014, section 2):** vendor COSMO radii for every element with an
  optimised radius; a literature radius for elements without one (they used Ciupka et al. 2010
  for Nd and Dy). Every metal radius in radii.cosmo is flagged as a guess, so all metal radii
  are replaced and H, C, N, O, Cl (optimised) keep the vendor values.
- **Production set:** `kalvoda` in `definitions/metal_radii.yaml` (Shannon CN 6 crystal radius
  x 2.00/0.88; Kalvoda et al. 2024 Table S2). Sn(II) has no Shannon radius and keeps the
  vendor 2.55 A. Au radii are Ahrens extrapolations: every Au result is flagged.
- **Production level `BP_TZVP_MR`** (registry status `amended`): the BP_TZVP optimization with
  the `kalvoda` radii, started from the published BP_TZVP final geometry of the selected
  candidate. A custom radius does not supply missing COSMO-RS metal parameters (spec 5.3): the
  low-quality-parameter messages and the relative-same-species scope (policy b) stay.
- **Sensitivity bracket:** `vendor` (KR0), `kalvoda_m10` (KR10) and `kalvoda_p10` (KRP10, +10 %,
  added 2026-12-07). Robust = same sign and |value| > RT in production and all bracket sets.
- **COSMOtherm note** `cosmo_radius_differs_from_default` is expected for the metals at
  BP_TZVP_MR. With deliberate literature radii for all metals, it no longer holds Au back.

Steps: (1) re-optimization pilot `configs/radius-mr-pilot.yaml` (8 exposed metal species,
including `fe2_2_cl_4_wat`, compared with `radius-kr`; pass mark 0.5 kJ/mol on transfer values);
(2) by the pilot result, promote the KR single points or re-optimize every species; (3) production COSMOtherm run and qualification; (4) KRP10 and the
robustness analysis around production.

## Production metal radii: results (2026-12-07)

**Pilot** (`radius-mr-pilot`, 8 metal species + medium constituents): re-optimization with the
kalvoda radii moved transfer values against the KR single points by up to 2.35 kJ/mol
(`fe3_2_cl`, Cl-Fe-Cl 127 -> 118 deg), 1.49 (`fe2_2_cl_4_wat`) and 0.58 (`pb2_4_cl`); the
others by at most 0.09. Above the 0.5 kJ/mol mark, so every species was re-optimized.
Non-metal constituents: within 0.083 kJ/mol.

**TURBOMOLE** (`production-mr-qualification`): 93/93 species re-optimized from the BP_TZVP
geometry (most in seconds; mixed Fe octahedra in minutes). Notes:
- `fe2_2_cl_4_wat` reaches the production electronic state (1.05 kJ/mol below production,
  same <S^2>); the wrong SCF state of the KR single points is gone.
- `au3_4_wat` and `au1_2_wat`: the BP_TZVP geometries were not minima. At the BP_TZVP_MR
  geometry the vendor-radius single point (MR0) is 100.5 and 17.5 kJ/mol below BP_TZVP; the
  re-optimization left the symmetric square-planar arrangement (no proton transfer, O-H 0.98 A).
  Both were held out of BP_TZVP production, so no earlier result is affected.

**Qualification** (`library qualify production-mr-qualification`): BP_TZVP_MR qualified
(benchmarks wat, cl pass). 89 files validated (scope relative_same_species for metals), 4
unverified for extreme sigma under the existing policy: bare `al3` and `fe3`, `al3_3_cl`,
`au3_2_cl_2_wat` (smaller radii concentrate the charge). Compared with BP_TZVP: 11 Au species
admitted, `fe3` and `al3_3_cl` lost. The radius note is classified `expected_literature_radius`
for the metals of `metal_radii.yaml` only. `library qualify` keeps one run's evidence, so the
BP_TZVP entries now read unverified; production no longer uses them (re-qualify with
`library qualify initial-screening-qualification` to restore them).

**Production run** `production-mr` (133 jobs, report `runs/production-mr/reports/summary.md`),
reactions computed. Against the vendor-radius production (`initial-screening`): non-metal
transfer values within 0.015 kJ/mol; metal transfer values change by up to 31.8 kJ/mol (bare
Pb2+), 13 of 726 change sign (bare Ag+ among them: radius 2.223 -> 2.93 A).

**Milestone 5 conclusions at BP_TZVP_MR:**
1. S02 most favourable for chloro complexes in 54/54 chloride exchanges (was 48/48; Au added).
2. S03 least favourable in 52/54; the two exceptions are ties of 0.3 and 0.9 kJ/mol
   (`exchange_au3_1_cl_3_wat`, `exchange_fe3_1_cl_5_wat`, the latter as before).
3. Anionic chloro complexes: 44 of 63 transfer values negative in S01, S02, S04 (was 38/57).
4. Preferred medium per species: cations S03, neutral S02, anions S01/S02 tie; unchanged.
5. H2O2 effect on metal species: median 0.92, max 2.82 kJ/mol (was 0.94, 2.89); the water
   effect is ordered by charge as before.

**Bracket** (`radius-mr0`, `radius-mr10`, `radius-mrp10`: single points on the production
geometry; `python tools/metal_radius_robustness.py mr`, CSV `library/analysis/radius_robustness_mr_*`):
- Metal covered: 20 (vendor), 30 (-10 %), 27 (production), 25 (+10 %) of 81.
- SCF check (energy must rise with the radius): `al3_3_cl` and `fe2_2_cl_4_wat` break it;
  their reactions are excluded from the robust counts.
- Preferred medium identical in all four for 73 of 77 species (all anions and neutral forms);
  changes only for exposed cations with margins below RT (`au1_2_wat`, `cu2_1_cl`,
  `fe3_2_cl`, `sn2`).
- Same-metal exchange order identical for 55 of 58 (`exchange_ag1_2_wat`, `exchange_pb2_4_wat`,
  `exchange_sn2_3_wat` change in one bracket set).
- Cross-metal (DES minus water, same oxidation state; robust = same sign, > RT in all four):
  Cu/Fe/Ni(II) still indistinguishable (1 of 132 robust). Pb(II) shifts toward its chloro
  complexes more than Cu(II) (38/42 robust), Fe(II) (19/23), Ni(II) (24/24) and Sn(II) (11/11);
  Sn(II) more than Cu(II) (16/20), Fe(II) (12/17), Ni(II) (8/8); Au(I) more than Ag(I) (11/11);
  Fe(III) more than Al(III) (18/26). Order: Pb > Sn(II) > {Cu, Fe, Ni}, as on 2026-12-05.

# Metal-radius extension (sensitivity study, 2026-12-05)

Approved by the user on 2026-12-05 as a documented exception to spec section 5.5. The full plan
(steps R0-R6, decisions, sources) is `claude/metal-radius-extension-plan.md` in the claude.ai
project. The production part of that exception is replaced by the amendment above.

## Why

At BP_TZVP the metals use the vendor radii.cosmo values: 2.223 A for Cu, Fe, Ni, Ag and Au
(flagged "some guess"), 2.55 A for Sn ("some guess"), 2.36 A for Pb and 2.153 A for Al
("reasonable guess"). Bare Cu2+, Fe2+ and Ni2+ therefore give identical results, and no
comparison between metals is defensible. The extension
recomputes the final COSMO surface with literature metal radii and keeps a conclusion only if it
survives a change of radius.

## What is implemented (R0)

- `definitions/metal_radii.yaml`: Shannon (1976) six-coordinate crystal radius x 2.00/0.88, the
  rule that reproduces Kalvoda et al. (2024) SI Table S2 exactly (tested for all nine ions).
  One radius per metal and oxidation state. Sets `kalvoda` (scale 1.0) and `kalvoda_m10`
  (scale 0.9). Sn2+ has no Shannon radius and keeps the vendor 2.55 A (scaled to 2.295 A in `kalvoda_m10`).
- `turbomole/radii.py`: loading, derivation (half-up rounding), provenance, and a gate:
  Shannon values not confirmed by Kalvoda Table S2 are blocked until
  `checked_against_clean_copy: true` is set after checking a clean copy of Shannon Table 1.
  Cu2+, Fe2+, Ni2+ and Pb2+ are confirmed by Kalvoda; Sn2+ uses a fixed value.
- Two TURBOMOLE protocols with registry status `sensitivity`: `BP_TZVP_KR` (kalvoda) and
  `BP_TZVP_KR10` (kalvoda_m10). Stage `kr_sp`: the BP_TZVP settings, run as a single point
  (ridft) on the final coordinates of the published BP_TZVP library entry and its selected
  candidate; only the metal radius changes. Job specs record the radius set (with the file
  hash) and the geometry source (coordinate and COSMO hashes).
- Files are published to `library/cosmo/BP_TZVP_KR*/` with readiness `unverified`; the
  production level is not touched.
- The COSMOtherm planner blocks sensitivity levels unless the run has `purpose: qualification`,
  so their results are always diagnostic.

## Commands of the R1 probe (historical, done 2026-12-05)

These reproduce the 2026-12-05 R1 probe; there is no need to run them again (the run is
archived in `runs/_archive/radius-probe`). The production steps are listed at the top.

R1 probe (Cu2+ only, confirmed radius 1.98 A):

```bash
uv run pcb-leaching turbomole plan radius-probe
uv run pcb-leaching turbomole prepare radius-probe
uv run pcb-leaching turbomole run radius-probe --progress
uv run pcb-leaching turbomole collect radius-probe
# check: grep -A2 '\$coord_rad' library/cosmo/BP_TZVP_KR/cu2_6_wat.cosmo  (Cu radius 1.98)
uv run pcb-leaching cosmo-rs plan radius-probe
uv run pcb-leaching cosmo-rs prepare radius-probe
uv run pcb-leaching cosmo-rs run radius-probe
uv run pcb-leaching cosmo-rs extract radius-probe
```

Then report the COSMOtherm warnings for the Cu files before anything else is run.

## Not yet implemented

R3 (metal surface share per species), R5 (robustness analysis and cross-metal exchange
reactions) and run configurations for R2/R4.

## R1 result (radius-probe, 2026-12-05)

- TURBOMOLE: all 7 single points completed and published to `library/cosmo/BP_TZVP_KR/`
  (readiness `unverified`, protocol status `sensitivity`). The `.cosmo` `$coord_rad` sections
  record Cu at 1.98 A; every other element keeps its vendor radius.
- COSMOtherm: all probe, affinity and salt jobs completed; 27/27 TAB cross-checks and 4/4 salt
  reconstructions agree. Native messages for the Cu files: the expected
  `cosmo_radius_differs_from_default` note (Cu only), plus the same `metal_low_quality_parameters`
  and COSMOperce notes as at BP_TZVP. No errors. The two COSMObase benchmarks were blocked
  because no COSMObase directory was mapped for the new level; fixed afterwards (KR levels use
  BP-TZVP-COSMO, valid because no non-metal setting differs).
- Non-metal constituents reproduce the production transfer values (s02_mal vs water, 353.15 K)
  within 0.02 kJ/mol: SCF noise of the repeated single point.
- Metal share of the screening surface: bare `cu2` 100 % (area 62.10 -> 49.27 A^2);
  `cu2_6_wat` 0 % at both radii (the six waters cover the metal completely).
- Transfer s02_mal vs water: `cu2` -34.93 -> -42.24 kJ/mol (-7.3); `cu2_6_wat` -20.704 ->
  -20.689 kJ/mol (+0.015). Salt transfer: `salt_cu2` -8.20 -> -15.47; `salt_cu2_6_wat` 6.03 ->
  6.08 kJ/mol.

Gate R1 passed: the radius is applied as intended and the only new message is the expected
radius note. No warning-policy entry is needed, because sensitivity levels are diagnostic only.

## R3 result: metal exposure at BP_TZVP (2026-12-05)

`pcb-leaching library metal-exposure` (writes `library/analysis/metal_exposure.csv`).
A metal counts as covered when its segments make up less than 0.5 % of the COSMO area.

- 81 published metal species: **21 covered, 60 exposed.** Every covered species has an exposed
  share of exactly 0 %, and every one is six-coordinate: all aqua and mixed chloride-water
  octahedra of Al, Fe(II), Fe(III) and Ni, plus `cu2_6_wat`, `sn4_6_cl` and the three Sn(IV)
  mixed complexes.
- Exposed by metal: Ag 7/7, Au 12/12, Pb 8/8, Cu 8/9, Sn 11/15, Fe 8/16, Ni 3/7, Al 3/7.
- Exposed shares range from 1.8 % (`al3_4_cl`) to 56 % (one-chloride species) and 100 % (bare
  ions). Tetrahedral chloro anions are 2-9 %, linear and low-coordinate species 30-56 %,
  hemidirected Pb(II) and Sn(II) 9-43 %.
- At BP_TZVPD_FINE the FINE cavity leaves 1-2 % exposed even for six-coordinate species
  (`cu2_6_wat` 2.10 %), so the covered/exposed split is specific to the BP_TZVP cavity.

Consequences: the radius cannot change any result for the 21 covered species, which already
differ between metals through geometry and ligand polarization alone. For the 60 exposed species
the radius enters, and R2/R4 measure by how much.

## R2 run configurations

`configs/radius-kr.yaml` and `configs/radius-kr10.yaml`: the initial-screening species, media and
modes at BP_TZVP_KR / BP_TZVP_KR10, `purpose: qualification`, conformer sets as in production.
Until `checked_against_clean_copy` is set, species of Ag(I), Al(III), Au(I), Au(III), Fe(III) and
Sn(IV) are blocked in the plan; the rest run. For Sn(II) the kalvoda radius equals the vendor
value (2.55 A), so `radius-kr` reproduces production for Sn(II) and only `radius-kr10` changes it.

## R2/R4 result (radius-kr, radius-kr10; 2026-12-05)

- TURBOMOLE: 52/52 single points completed per set (non-metal constituents and the Cu(II),
  Fe(II), Ni(II), Pb(II), Sn(II) species); Ag, Al, Au, Fe(III), Sn(IV) wait for the Shannon check.
- COSMOtherm: every planned job completed except those also blocked in production (the S03 dry
  counterpart is undefined). Benchmarks ran. Native messages fall in known classes only.
- Non-metal constituents reproduce production transfer values within 0.08 kJ/mol.
- **SCF-state artefact:** `fe2_2_cl_4_wat` (covered, identical geometry and cavity) converged in
  both single points to a solution 8.27 kJ/mol above the production one, with the same <S^2>; its
  transfer values move by 1.3-2.4 kJ/mol for that reason alone. Other covered species agree within
  0.3 kJ/mol. For exposed species a radius effect and a state change cannot be told apart from
  these runs; a single point with vendor radii on the same geometry would separate them.

## R5, first pass (`tools/metal_radius_robustness.py`)

Production (vendor radii) vs kalvoda vs kalvoda_m10, reported media, 353.15 K (S04 333.15 K):

1. **Preferred medium per metal species**: identical in all three sets for 38 of 40 species
   (all 12 anions, all 9 neutral forms, 17 of 19 cations). The two changes (`cu2_1_cl`, bare
   `sn2`) are exposed cations whose S03 lead is below RT and switches to S02 only in
   kalvoda_m10. Conclusion 4 (charge sets the preferred medium) holds.
2. **Same-metal exchange order (S01/S02/S03)**: identical for 29 of 30 reactions; the exception
   is `exchange_sn2_3_wat` in kalvoda_m10. Conclusions 1-2 hold for the metals tested.
3. **Cross-metal exchange (DES minus water)**: 104 reaction-medium values, 37 robust (same sign
   in all three sets and above RT in each). All robust ones involve Pb: relative to water, every
   DES shifts Pb(II) toward its chloro complexes more than Cu(II), Fe(II) or Ni(II) (by 4-15
   kJ/mol), and more than Sn(II) for PbCl4 2- vs PbCl2. Among Cu(II), Fe(II) and Ni(II) no
   difference is robust: values stay below RT or change sign with the radius.

## Shannon check and control level (2026-12-05)

- Every Shannon crystal radius in `metal_radii.yaml` was checked against page images of the
  published Table 1 (pp. 752-753): Ag+ VI 1.29, Al3+ VI .675, Au+ VI 1.51 and Au3+ VI .99
  (both from Ahrens, flag A), Fe3+ VI HS .785, Sn4+ VI .830. All agree; the table has no Sn2+
  entry. `checked_against_clean_copy` is now true, so every metal can run.
- New control level `BP_TZVP_KR0` (radius set `vendor`): the same single point with the vendor
  radii. Its difference from production is the SCF-path effect alone (as for `fe2_2_cl_4_wat`);
  subtracting it from KR/KR10 leaves the radius effect. Run configuration `configs/radius-kr0.yaml`.

## R5, final (all metals, with the vendor-radius control; 2026-12-05)

`python tools/metal_radius_robustness.py` (CSV files `library/analysis/radius_robustness_*.csv`).
Runs: production (P), `radius-kr0` (KR0, vendor radii), `radius-kr` (KR), `radius-kr10` (KR10);
93 species per level, all metals. Robust = same sign in KR0, KR and KR10 and |value| > RT in each.

**SCF control.** KR0 reproduces production for every species within 0.5 kJ/mol except three:
`ni2_4_cl` (KR0 +17.4 kJ/mol; KR and KR10 agree with production), `fe2_2_cl_4_wat` (+8.27 in all
three single points) and `ni2_2_cl` (+2.85). These single points reach other SCF solutions of the
same spin; reactions that contain them are excluded from the robust counts (264 of 1368 values).
Non-metal transfer values: KR0 vs production within 0.084 kJ/mol.

**Metal exposure after the change of radius:** 21 covered at vendor radii, 27 with kalvoda,
30 with kalvoda_m10 (smaller radii bury more metals).

**Milestone 5 conclusions:**
- Preferred medium per metal species (S01/S02/S03): identical in all four runs for 65 of 68
  (19/19 anions, 17/17 neutral forms, 29/32 cations). The three changes (`cu2_1_cl`, `fe3_2_cl`,
  bare `sn2`) are exposed cations whose margin is below RT. Conclusion 4 holds.
- Same-metal exchange order: identical for 50 of 52 reactions (exceptions `exchange_ag1_2_wat` in
  KR and `exchange_sn2_3_wat` in KR10). Conclusions 1-2 hold.

**Cross-metal exchange, DES minus water** (A-X + B-Y -> A-Y + B-X). Pairs of different oxidation
state mix a change of charge distribution into the value, so only same-oxidation-state pairs are
read as metal effects:
- Cu(II), Fe(II), Ni(II): 1 robust value of 132 (Cu/Fe 1/36, Cu/Ni 0/20, Fe/Ni 0/76). At this
  level of theory the DESs do not distinguish the first-row divalent metals.
- Pb(II) shifts toward its chloro complexes more than Cu(II) (39 of 43 robust values), Fe(II)
  (19/23) and Ni(II) (8/8). The opposite values are the CuCl3-/CuCl2 step (Cu takes the third
  chloride more readily) and its analogues.
- Sn(II) more than Cu(II) (16/20) and Fe(II) (12/17); Pb(II) more than Sn(II) (7/7).
  Divalent order of the DES-induced shift toward chloro complexes: Pb > Sn > {Cu, Fe, Ni}.
- Au(I) more than Ag(I) (12/12 robust of 32).
- Fe(III) more than Al(III) (23 of 31 robust of 76); Au(III) vs Al(III) or Fe(III): none robust.
- Of the 144 values whose four species are all covered (radius-independent by construction), 80
  are robust; they involve Al, Fe(II), Fe(III) and Ni octahedra.

Caveats: every Pb, Ag and Au species and most Sn(II) species are exposed; Kalvoda et al. (2024)
found that COSMO-RS with one explicit shell gets the Pb(II) hydration number wrong; the Ag and Au
radii are extrapolated (Au from Ahrens). The values are solvation contributions only, not
equilibrium constants, and are diagnostic (sensitivity levels).
