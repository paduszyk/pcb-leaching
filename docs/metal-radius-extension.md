# Metal-radius extension (sensitivity study)

Approved by the user on 2026-12-05 as a documented exception to spec section 5.5. The full plan
(steps R0-R6, decisions, sources) is `claude/metal-radius-extension-plan.md` in the claude.ai
project. This file describes what is implemented in the repository.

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

## Commands (on the Mac)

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
