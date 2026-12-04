# Milestone 5 plan: targeted extensions

Status: draft for approval, 2026-12-04. No item starts before the user approves it.
It builds on `docs/milestone-4-analysis.md`. Qualified level: BP_TZVP only.

## Why these extensions (spec 15, Milestone 5: "literature and initial results")

* **Initial results.** Milestone 4 found that the preferred solvent is set by the charge of
  the assumed species form: cations do best in S03, neutral forms in S02, anions in S01. The
  species form spreads values by 21–73 kJ/mol. A metal-level conclusion therefore needs to
  know which forms each medium favours *relative to each other*, which is a reaction
  question. Milestone 4 could not answer it under policy (b).
* **Literature.**
  * Hartley et al., Inorg. Chem. 2014, 53, 6280 (EXAFS of 25 metal salts in four DESs and
    five ionic liquids): metal speciation in DESs is not fundamentally different from that
    in chloride ionic liquids. Mixed coordination with solvent species appears when the
    anions coordinate more weakly.
  * Hartley et al., PCCP 2022, 24, 24105: the high chloride concentration of ChCl DESs
    generally dominates speciation, and metals dissolve as chlorometallates.
  * For Cu(II) in ChCl/water mixtures (EXAFS, "Speciation of Copper(II) Complexes in an
    Ionic Liquid Based on Choline Chloride and in Choline Chloride/Water Mixtures"), the
    form changes with water content. The fully hydrated ion appears without ChCl, mixed
    chloro–aqua complexes appear up to 50 wt% ChCl, and [CuCl4]2- appears above that.

  Our media contain substantial water, so the chloro/aqua exchange equilibrium is the
  relevant question. Organic (HBD) complexes are not the first priority while chloride
  dominates.

## Item 1: solvation contributions of exchange reactions (first, main work)

**User decision 2026-12-04:** exchange reactions only. No formation reactions from bare ions.

### Reactions

Every exchange starts from the metal's aqua reference used in the spec (`ag1_4_wat`,
`cu2_6_wat`, `ni2_6_wat`, `fe2_6_wat`, `fe3_6_wat`, `al3_6_wat`, `pb2_6_wat`, `sn2_4_wat`,
`sn4_6_wat`). `wat` and `cl` are free solvent species.

| Group | Source | Defined | Computable now | Not computable |
|---|---|---:|---:|---|
| Mixed chloro–aqua products | spec 9.8.1 (`exchange_*`) | 29 | 22 | no product file: `ag1_2_cl_2_wat`, `cu2_1_cl_5_wat`, `cu2_2_cl_4_wat`; Au held: 4 |
| Pure chloro products, e.g. `cu2_6_wat + 4 cl -> cu2_4_cl + 6 wat` | new, user-defined (spec 9.8 allows them) | 31 | 26 | `ni2_3_cl` (no file); Au held: 4 |
| Other hydration numbers, e.g. `cu2_6_wat -> cu2_4_wat + 2 wat` | new, user-defined | 4 | 4 | — |
| **Total** | | **64** | **52** | |

The new definitions go into a separate file, `definitions/reactions_extensions.csv`, so the
spec's normative 138 stay unchanged. They pass the same element, charge and identity checks
(`validate_reactions`). With them, every validated form of a metal is expressed relative to
the same aqua reference.

### Quantity

The primary quantity is the change in each reaction's solvation contribution on going from
pure water to a medium M, at the same temperature:

    ΔΔ_r,solv(M) = Σ_i ν_i [μ*_i(M) − μ*_i(water)]

* μ* is the native pseudo-chemical potential (the quantity already behind the transfer
  tables), taken at each medium's actual composition. `cl` and `wat` enter at their finite
  mole fractions in the media.
* The reaction is charge-balanced, so single-ion convention terms cancel.
* A negative value means the medium shifts the exchange toward the products (the chloro
  side) more than water does.
* This is a solvation contribution, not a reaction Gibbs energy. No absolute formation or
  equilibrium constants are computed (spec 9.8).

The secondary quantity compares the DES media with each other (among S01/S02/S03/S04 and
their variants), adding the ligand composition term RT Σ ν_i ln x_i for `cl` and `wat`. The
water reference has no chloride, so this term is only defined between chloride-containing
media. The metal species' own concentrations are unknown, so no Q or speciation is reported.

### Validity

A new scope, `same_metal_reaction`, will be recorded in `qualification_policy.yaml`. It
applies only to balanced exchanges between validated forms of one metal. Metal parameter
errors appear on both sides but cancel only partly, least for exchanges that change the
coordination number (6 → 4) or the cavity shape. Results carry this scope and the caveat.
Cross-metal comparisons stay forbidden.

### Implementation

1. Loader and validator support for `reactions_extensions.csv`, with tests for balance,
   identity and stoichiometric signs.
2. Extraction step `reaction_solvation.csv`: one row per reaction, medium and temperature,
   with source rows, scope and the components missing for any non-computable reaction.
   Built from already extracted μ*, with no new native jobs. Opt-in via
   `modes.reaction: true`. A test against a hand-computed example from native fixtures.
3. Report section: per metal, ΔΔ_r,solv for each form relative to its aqua reference in
   each real medium; the medium-vs-medium comparison with the ligand term; robustness to
   S03 hypotheses (item 2).
4. Analysis note: does any medium favour a different form than the charge pattern
   suggests, and is this consistent with the literature for Cu?

## Item 2: S03 composition sensitivity (COSMOtherm only, minutes)

The S03 media use the selected hypothesis `neutralization_zwitterion`, which is provisional.
The other defined hypothesis, `neutralization_neutral_glycine`, uses `gly` (validated, full).

* A configuration `initial-screening-s03-glycine.yaml` covers S03 `B_water` and `reported`
  under the alternative hypothesis, with the same species. That is 2 media × (affinity, γ,
  salt) plus the water reference already available.
* Reported: S03 transfer values, the charge pattern and the reaction solvation
  contributions under both hypotheses. A conclusion about S03 counts as robust only if it
  holds under both.

## Item 3: conformer-ensemble test (COSMOconf, one compound)

The single-structure approximation is untested for the flexible medium constituents. The
glycine sensitivity comparison (8.3 kJ/mol between two conformers) shows it can matter.

* **Compound:** malonic acid (`mal`), a constituent of S02 and S03, with two rotatable
  carboxyl groups. Choline would come next.
* **The user runs COSMOconf** on the Mac. Before use, the files must match BP_TZVP: same
  functional, basis, cavity and radii, and the same TURBOMOLE version. They are qualified
  like any other file: a probe per conformer, and the message rules apply.
* **Pipeline:** minimal support for several conformer files of one compound in the
  COSMOtherm input (native conformer treatment), opt-in per species.
* **Decision rule:** rerun the affected media and compare all transfer values and reaction
  contributions with the single-structure results. If every change is below RT
  (2.94 kJ/mol), the approximation is adequate and ensembles stop here. Otherwise extend
  them to the other flexible constituents (choline, `hmal`, `glyzw`).

## Not in Milestone 5 (deferred, with reason)

* **Formation reactions from bare ions:** user decision. Bare-ion cavities are also not
  element-specific (2.223 Å for Cu/Fe/Ni/Ag).
* **The 21 optional organic complexes:** chloride dominates speciation in ChCl DESs. Revisit
  if item 1 shows a medium where chloro forms are disfavoured.
* **Full reaction free energies, equilibrium constants, speciation:** no reference
  thermochemistry (spec 9.8).
* **Au** (BIOVIA radius), **FINE** (unqualified), **redox** (Milestone 6).

## Order, effort, gate

1. Item 1, the code: definitions, extraction, report and tests. No native jobs. The user
   reruns `cosmo-rs extract` and `report` on the Mac.
2. Item 2: configuration and one short COSMOtherm run on the Mac.
3. Item 3: after the user supplies the COSMOconf output for `mal`.

**Gate:**
* all reaction definitions pass validation;
* the hand-computed example matches;
* ruff and pytest pass;
* every reported value carries its scope;
* conclusions are stated only where they hold under both S03 hypotheses and, after item 3,
  within the conformer tolerance.

## Decisions needed from the user

1. Approve this plan, including the 35 user-defined exchanges and the
   `same_metal_reaction` scope.
2. For item 3: confirm that COSMOconf can produce BP_TZVP files with the same protocol, and
   which TURBOMOLE version it uses.
