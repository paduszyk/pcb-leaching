# Milestone 5: summary (closed 2026-12-05)

Targeted scientific extensions (spec 15, Milestone 5). Plan: `docs/milestone-5-plan.md`,
approved by the user on 2026-12-04. Qualified level: BP_TZVP only.

## What was done

| Item | Result | Details |
|---|---|---|
| 1. Exchange-reaction solvation contributions | 35 user-defined exchanges (pure chloro, hydration numbers) plus the spec's 29. Opt-in `cosmo-rs reactions RUN`, scope `same_metal_reaction`, 52/64 computable. Exchange reactions only (user decision); no formation reactions | `docs/milestone-5-exchange-results.md` |
| 2. S03 composition hypothesis | `neutralization_neutral_glycine` vs the selected zwitterion hypothesis | `docs/milestone-5-s03-sensitivity.md` |
| 3. Conformer ensembles | COSMOconf (`BP-TZVP-COSMO+GAS_18`) for the flexible medium constituents. The test runs failed the plan's decision rule, so the ensembles were adopted in production (user decision 2026-12-05) | `docs/milestone-5-conformer-results.md` |

## Update 2026-12-07: production metal radii

Production moved to level **BP_TZVP_MR** (literature metal radii, Grabda et al. 2014 practice;
spec 5.5 amendment, user decision 2026-12-07; `docs/metal-radius-extension.md`). Run
`production-mr` replaces `initial-screening` as the production run; the latter remains the
record of the vendor-radius production. All five conclusions below hold at BP_TZVP_MR and
across the radius bracket (vendor, -10 %, +10 %). Coverage: 89 validated species (Au admitted;
`fe3`, `al3_3_cl`, `au3_2_cl_2_wat` and `al3` unverified for extreme sigma). The limit "bare
Cu/Fe/Ni ions share one cavity" no longer applies; Cu, Fe and Ni(II) are still
indistinguishable in the DES (1 robust value of 132). The sections below describe the state of
2026-12-05 (BP_TZVP).

## Production state after Milestone 5

* **Library files used:**
  * `mal` (4 conformers), `ch` (2) and `hmal` (3) are conformer sets.
  * `glyzw` uses a replacement structure (COSMOconf found one conformer).
  * All four are published with `library add-conformers` (local manifest
    `library/conformers/BP_TZVP/manifest.json`) and qualified as validated, full scope.
  * Each set was checked against the library file (program line, COSMO settings, radii,
    formula, screening charge).
* **Species:** 80 validated at BP_TZVP. 13 unverified: 12 Au (radius question with BIOVIA)
  and bare `al3` (extreme σ).
* **The production rerun reproduces the diagnostic `ensemble-test` exactly** (difference 0 in
  880 transfer, 416 exchange and 561 salt values).
* **Cross-checks:** all 1213 `.out`/`.tab` pairs and 663 salt reconstructions agree, with no
  σ-profile problems. Benchmarks are unchanged (wat, cl, na pass; for fails by 0.02 kJ/mol,
  accepted; gly is a sensitivity comparison).
* **Snapshot of the single-structure production results**, to which the Milestone 4 numbers
  refer: `runs/_archive/initial-screening-single-structures-2026-12-05`.

## Conclusions that hold in every variant

The variants are single structures, the malonic acid ensemble, all ensembles, and both S03
hypotheses.

1. **S02 is the real medium that shifts chloro/aqua exchange equilibria furthest toward the
   chloro complexes:** 48/48 chloride exchanges, every metal and charge.
2. **S03 shifts them least:** 47/48 with ensembles. The one exception is a tie (1.1 kJ/mol).
3. **Anionic chloro complexes are favoured over pure water** in S01, S02 and S04.
4. **Per species, the charge sets the preferred medium.** Cations do best in S03, apart from
   ties among bare ions. Neutral forms do best in S02. Anions do equally well in S01 and S02:
   the Milestone 4 statement "S01" is revised, because its margins are below RT.
5. **H₂O₂ has a negligible solvation effect.** Water content has large effects, ordered by
   charge.

## Limits that remain

* **S03 magnitudes are qualitative.** They depend on the conformer treatment (up to 44 kJ/mol)
  and on the composition hypothesis (up to 13 kJ/mol).
* **No cross-metal comparison or selectivity:** policy (b), and the bare Cu/Fe/Ni ions share
  one cavity.
* **No absolute reaction free energies, equilibrium constants or speciation.**
* **One level only (FINE unqualified).** Au and the FINE questions wait for BIOVIA.

## Code added in Milestone 5

* **Reactions:** `definitions/reactions_extensions.csv`; `thermodynamics/reactions.py` and the
  `cosmo-rs reactions` command; a report section.
* **Conformer sets:**
  * native conformer blocks in the input builder;
  * `conformer_sets` in run configs, for qualification runs only;
  * per-conformer stale checks and σ-profile checks;
  * the `library/conformers.py` publication layer and the `library add-conformers` command.
* **Tests** for each of these.
