# Milestone 5, item 1: exchange-reaction solvation contributions

Run `initial-screening`, BP_TZVP, 2026-12-04 (verified on the Mac: ruff and pytest pass; the Mac output is identical to the sandbox computation). The data comes from
`runs/initial-screening/cosmo-rs/extracted/reaction_solvation.csv`, written by
`pcb-leaching cosmo-rs reactions initial-screening` from the extracted chemical potentials.
No native jobs were run. Method, scope and caveats: `docs/milestone-5-plan.md`, item 1.

**Scope.** Results are valid within one metal only (`same_metal_reaction`). These are
solvation contributions and their changes between media, not reaction Gibbs energies,
equilibrium constants or speciation. S03 is provisional (composition hypothesis). The metal
species are treated at infinite dilution. The ligand term uses the mole fractions of free
Cl⁻ and water from the defined compositions.

## Coverage

* 64 exchange reactions were evaluated (29 from the spec, 35 user-defined). 52 were computed
  in all 11 media (572 rows).
* 12 were not computable: 3 lack a product structure (`ag1_2_cl_2_wat`, `cu2_1_cl_5_wat`,
  `cu2_2_cl_4_wat`), `ni2_3_cl` lacks one too, and 8 involve held Au species.
* The ligand term is not defined in the `A_dry` media, where free water is absent.
* Hand check: `cu2_6_wat + 4 Cl⁻ → cu2_4_cl + 6 wat` in S01 (reported) was recomputed by
  hand from the raw μ* values. ΔΔ_r,solv = −22.277 kJ/mol, ligand term = +23.947 kJ/mol,
  identical to the code to 10⁻⁴ kJ/mol.

## Findings

> **Robustness** (items 2 and 3, `docs/milestone-5-s03-sensitivity.md`,
> `docs/milestone-5-conformer-results.md`):
> * S02 is the most favourable medium for chloro complexes in 48/48 chloride exchanges, under
>   both S03 hypotheses and with conformer ensembles.
> * S03 is the least favourable in 47/48 with ensembles (one tie).
> * The numbers below are single-structure values. With ensembles, S02 exchanges shift by up
>   to −5.5 kJ/mol and S03 exchanges by up to −44 kJ/mol, so S03 magnitudes are qualitative.

### 1. The solvents rank the same way for every chloride exchange (robust)

Compare the 48 chloride exchanges in the three real media at 353.15 K, using ΔΔ_r,solv plus
the ligand term. This is the reaction's Gibbs energy change between media at a fixed
metal-species ratio, so the pure-water reference cancels. The order is the same in all 48
cases, for every metal and every product charge:

**S02 (most favourable to the chloro form) < S01 < S03.**

| Pair | Min | Median | Max |
|---|---:|---:|---:|
| S01 − S02, kJ/mol | 1.4 | 3.6 | 8.2 |
| S03 − S02, kJ/mol | 7.6 | 19.6 | 67.7 |

* **The S01−S02 gap scales with the number of chlorides exchanged.** It is 1.4–1.9 kJ/mol
  for one Cl⁻ and 8.2 kJ/mol for six (`sn4_6_cl`). It therefore comes mostly from the free
  chloride and water terms, which are fully validated species, not from the metal
  parameters.
* **This resolves the Milestone 4 contradiction.** Per species, the preferred solvent flipped
  with the charge of the form. At the reaction level, which compares the forms of one metal
  against each other, the media order the exchange equilibria consistently. S02 pushes every
  metal furthest toward chloro complexes and S03 least.
* **In S03 the shift toward the aqua side is large:** a median of 19.6 kJ/mol against S02.
  Two things cause it: the solvent favours cations, and the composition term is less
  favourable. This depends on the S03 composition hypothesis, so it is provisional until
  item 2.

### 2. Relative to pure water, the media favour chloro forms of M(I)/M(II) and anionic forms of M(III)/M(IV)

ΔΔ_r,solv alone, without the ligand term, compares each medium with pure water:

* **Ag, Cu, Fe(II), Ni, Pb, Sn(II):** in S01, S02 and S04, the chloride exchanges are
  shifted toward the chloro product. The shift is largest for the anionic complexes
  (−13 to −44 kJ/mol, for example `cu2_3_cl` −33.8 in S01). There are two exceptions, both
  with a monocationic product: `cu2_1_cl` (+4.0 to +5.8) and `sn2_1_cl_2_wat` in S01 (+0.7).
  In S03 the shifts are smaller and often positive.
* **Al, Fe(III), Sn(IV):**
  * Exchanges to cationic products are disfavoured relative to water in S01–S03
    (+3.8 to +63 kJ/mol).
  * Neutral products are near zero or favoured in S01, S02 and S04, but disfavoured in S03
    (+15 to +61).
  * Anionic chloro complexes (`al3_4_cl`, `fe3_4_cl`, `sn4_5_cl`, `sn4_5_cl_1_wat`,
    `sn4_6_cl`) are favoured in S01, S02 and S04 (−14 to −38) and disfavoured in S03
    (+1.7 to +39).
* **Hydration-number exchanges** (`cu2_4_wat`, `pb2_4_wat`, `sn2_3_wat`, `ag1_2_wat`): the
  changes are small (−8 to +4 kJ/mol) and barely depend on the medium (spread ≤ 1.2 kJ/mol
  among the reported media). The media hardly distinguish hydration numbers.

### 3. H₂O₂ and water

* **Adding H₂O₂** (B_water → reported) changes the exchange terms with ligands by −1.8 to
  +4.2 kJ/mol. That is mostly below RT, and slightly above it for the exchanges that
  release the most water.
* **Water content:** there is no dry-vs-wet comparison with the ligand term, because free
  water is absent in A_dry. Without the ligand term, A_dry favours the chloro product more
  than B_water in all 144 cases (48 chloride exchanges × S01, S02, S04). This is consistent with the literature on Cu(II) in ChCl/water, where
  [CuCl₄]²⁻ appears at high ChCl and mixed chloro–aqua complexes at higher water content.
  The correspondence is qualitative only.

## What this does and does not show

* **It shows** which way, and by how much in free energy, each medium shifts each chloro/aqua
  exchange of a given metal, relative to another medium at the same temperature.
  Translated: a shift Δ in the third table changes the product/reactant ratio by a factor
  of exp(−Δ/RT). An example is S03 vs S02 for `cu2_4_cl` (+23.1 kJ/mol), about 10⁻³·⁴ at
  353 K, under the stated model assumptions.
* **It does not show** which form dominates in any medium (no absolute equilibrium constants),
  nor anything across metals.

## Next

* **Item 2 (S03 hypothesis):** does the S02 < S01 < S03 order and the size of the S03 shift
  survive `neutralization_neutral_glycine`?
* **Item 3 (conformers):** the malonic acid ensemble test.
