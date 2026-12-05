# Metal-radius extension (sensitivity study)

Approved by the user on 2026-12-05 as a documented exception to spec section 5.5. The full plan
(steps R0-R6, decisions, sources) is `claude/metal-radius-extension-plan.md` in the claude.ai
project. This file describes what is implemented in the repository.

## Why

At BP_TZVP every metal uses TURBOMOLE's 2.223 A placeholder COSMO radius, so bare Cu2+, Fe2+
and Ni2+ give identical results and no comparison between metals is defensible. The extension
recomputes the final COSMO surface with literature metal radii and keeps a conclusion only if it
survives a change of radius.

## What is implemented (R0)

- `definitions/metal_radii.yaml`: Shannon (1976) six-coordinate crystal radius x 2.00/0.88, the
  rule that reproduces Kalvoda et al. (2024) SI Table S2 exactly (tested for all nine ions).
  One radius per metal and oxidation state. Sets `kalvoda` (scale 1.0) and `kalvoda_m10`
  (scale 0.9). Sn2+ has no Shannon radius and keeps 2.223 A (scaled in `kalvoda_m10`).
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
uv run pcb-leaching cosmo-rs run radius-probe --progress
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
