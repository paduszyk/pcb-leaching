# Milestone 4: initial production analysis

Run `initial-screening`, 2026-12-04. The final state comes after re-qualification and the
second production COSMOtherm pass (22:15). Sources: `runs/initial-screening/reports/summary.md`,
`runs/initial-screening/manifest.csv` and `runs/initial-screening/cosmo-rs/extracted/*.csv`.

**Scope.** BP_TZVP is the only qualified level. Metal results are valid only for comparing the
same species across media (`relative_same_species`, policy b). The values are
infinite-dilution transfer descriptors relative to pure water. They are not equilibrium
speciation or leaching yields. S03 media are provisional (`neutralization_zwitterion`).
Au is held (radius question with BIOVIA). RT = 2.94 kJ/mol at 353.15 K.

## 1. What ran

* **TURBOMOLE:** 179 candidates. 156 completed, 22 invalid, 1 blocked (bare Sn(IV)).
  141 succeeded at the first attempt, 21 at the second and 16 at the third.
  Four species have no valid candidate:
  * `cu2_1_cl_5_wat` and `cu2_2_cl_4_wat`: an axial water dissociates or the SCF fails. This
    was expected.
  * `ag1_2_cl_2_wat`: a water dissociates.
  * `ni2_3_cl`: the SCF fails.

  The other 14 invalid candidates (5 Au; `fe2_2_cl`, `fe2_3_cl`, `fe2_4_cl`,
  `ni2_4_cl`, `cu2_2_cl` lin; `fe2_3_cl_3_wat` m3; one `sn2_2_cl_2_wat` geometry) each have
  another geometry or multiplicity of the same species that is valid.
* **COSMOtherm, final pass:** 80 probes, 39 medium jobs (affinity, γ and salt on 13 media)
  and 5 benchmarks were completed. 21 jobs were blocked by the gate, all on purpose:
  * 13 unverified files: 12 Au plus `al3`;
  * 5 species with no file;
  * 3 S03 `A_dry` jobs, which are not defined.

  No blocked message appears in any production job.
* **Cross-checks:** all 1213 `.out`/`.tab` chemical-potential pairs agree, and so do all 663
  salt reconstructions.

## 2. Coverage of metal species (86 planned)

| Metal | Planned | Validated | Unverified | No valid file |
|---|---:|---:|---:|---:|
| Ag | 8 | 7 | 0 | 1 |
| Al | 7 | 6 | 1 (`al3`, extreme σ) | 0 |
| Au | 12 | 0 | 12 (held, radius) | 0 |
| Cu | 11 | 9 | 0 | 2 |
| Fe | 16 | 16 | 0 | 0 |
| Ni | 8 | 7 | 0 | 1 |
| Pb | 8 | 8 | 0 | 0 |
| Sn | 16 | 15 | 0 | 1 |
| **Total** | **86** | **68** | **13** | **5** |

## 3. Decisions taken during the analysis (user, 2026-12-04)

The first pass validated 58 metal species. Eleven non-Au species were blocked by native
messages that were new to the registry. The following was decided:

1. **COSMOperce "atoms not connected"** (`pb2_1_cl_3_wat`, `pb2_2_cl_4_wat`, `pb2_4_cl`,
   `pb2_6_wat`, `sn2_2_cl_2_wat`, `sn2_4_cl`) and **"charge too large"** (|q| > 2):
   `not_used_at_level` at BP_TZVP, as for the earlier COSMOperce messages (manual p. 264,
   fn. 87). New rules: `perce_atoms_not_connected`, `perce_charge_too_large`. The geometries
   are intact: Pb–L 2.46–2.96 Å and Sn–L 2.53–2.84 Å. These long M(II)–L bonds are beyond the
   perception cutoff.
2. **"E_COSMO-E_GAS of compound … is exceptionally large":** registry bug. The
   `gas_energy_estimated` pattern (harmless, gas-phase only) missed this wording and was
   corrected.
3. **Bare `al3` stays out.** Its observed σ of 0.0517 e/Å² is outside the parameterized
   range. New rule `extreme_sigma`, deliberately without a policy entry.
4. **COSMObase comparisons are relabelled.** The extractor now compares the two geometries
   (element-wise interatomic distances, independent of orientation and atom order). Pairs
   within `geometry_max_dev_a` = 0.01 Å are protocol-equivalence benchmarks with a pass/fail
   verdict. Other pairs are scientific sensitivity comparisons without one (spec 5.5.4).

   | Species | Geometry Δ Å | ΔMu kJ/mol | σ L1/area | Result |
   |---|---:|---:|---:|---|
   | `wat` | 3.2e-4 | -5e-5 | 0.002 | pass |
   | `cl` | 0 | 0 | 0 | pass |
   | `na` | 0 | 0 | 0 | pass |
   | `gly` | 2.26 | 8.28 | 0.89 | sensitivity comparison: the conformer differs. Glycine's conformer matters (8.3 kJ/mol) |
   | `for` | 6.6e-4 | 0.020 | 0.029 | **fail (open, see section 5)** |

   COSMOconf conformer ensembles are deferred to Milestone 5. The first test will be one
   medium constituent.

Re-qualification then validated 10 more species. `al3` and the Au species remain out.

## 4. Findings (68 metal species)

### 4.1 The charge of the species form sets the preferred solvent

> **Revised in Milestone 5** (`docs/milestone-5-conformer-results.md`):
> * "Anions: S01" is not resolved. The S01 − S02 margins are below RT and change sign with
>   conformer ensembles, so read it as an S01/S02 tie.
> * The S03 magnitudes depend strongly on the conformer treatment of hydrogen malonate (up to
>   38 kJ/mol for highly charged cations).

Comparison: the three real solvents at 353.15 K (`reported` media S01, S02, S03), species by
species. Lower values are more favourable.

| Charge of form | Species | Most favourable | S03 − best of S01/S02, kJ/mol |
|---|---:|---|---|
| positive (+1 to +4) | 32 | S03 in 31; `fe3_2_cl` S02 by 0.04 (a tie) | −43.9 to +0.04 |
| neutral | 17 | S02 in all | +1.4 to +6.4 |
| negative (−1, −2) | 19 | S01 in all | +3.9 to +10.1 |

* **S03 vs S01/S02 flips with charge**, and the size grows with charge. The S03 advantage
  is largest for the highly charged aqua ions: `sn4_6_wat` −43.9, `al3_6_wat` −22.3 and
  `fe3_6_wat` −16.7 kJ/mol. S03 is the only medium with Na⁺ and malonate/glycinate ions. Its
  composition is a hypothesis, so the size of this effect is provisional too.
* **S01 and S02 can't be told apart.** Across the 68 metal species, |S01 − S02| has a median
  of 0.64 kJ/mol and a maximum of 2.06 kJ/mol, below RT. The order is systematic (S02 lower
  for cations and neutral forms, S01 lower for anions), but its size is within what this
  level can resolve.
* **Consequence: there is no metal-level solvent ranking.** Every metal has forms of opposite
  charge in the library, so its ranking depends entirely on which form dominates. That is a
  speciation question outside this screen. This is why the built-in robustness check returns
  "not robust" for every metal and descriptor at 353.15 K: the cause is systematic, not
  numerical noise. The only "robust" verdict left (Al, species transfer, 333.15 K) compares
  just the A/B/C variants of S04, so it says nothing about the choice of solvent. Pb and Sn
  lost their earlier 333.15 K "robust" verdicts once their anionic forms were added.
* **Salt descriptors show the same split** (first pass, 43 salts): salts of cationic
  complexes are most favourable in S03 (26), salts of anionic complexes in S02 (16) or
  S01 (1).

### 4.2 Species sensitivity is larger than solvent sensitivity

Spread of the transfer value across the forms of one metal in one medium (S01 reported):

| Metal | Spread, kJ/mol | Note |
|---|---:|---|
| Sn | 72.9 | includes Sn(IV) aqua |
| Fe | 69.9 | includes Fe³⁺ |
| Cu | 37.9 | |
| Ni | 37.0 | |
| Al | 34.2 | |
| Pb | 28.6 | |
| Ag | 20.6 | |

The S01/S02 gap (≤ 2.1 kJ/mol) is far smaller. The assumed species form matters more than
the solvent.

### 4.3 Water and H₂O₂ (matched compositions)

* **Water (A_dry → B_water, S01, S02, S04):** large and ordered by charge.

  | Charge | Change, kJ/mol |
  |---|---|
  | +4 | +49.4 to +51.5 |
  | +3 | +34.3 to +44.8 |
  | +2 | +23.0 to +32.3 |
  | +1 | +10.0 to +21.2 |
  | 0 | +4.2 to +15.1 |
  | −1 | −0.7 to +14.1 |
  | −2 | −17.9 to +5.3 |

  The water in the formulations removes most of the dry DES's advantage for cations and
  helps dianions.
* **H₂O₂ (B_water → reported, all four formulations):** −0.37 to +1.91 kJ/mol for every
  metal species with |q| ≤ 2 (256 rows). The highly charged ions go up to +2.8 (q = +3) and
  +3.2 (q = +4, `sn4_6_wat`), at or just above RT. At the reported concentrations, H₂O₂ has
  no meaningful solvation effect. Any role it plays in leaching is chemical (oxidation), and
  this screen does not model that (spec Milestone 6).

### 4.4 Matched level comparison

Not possible. BP_TZVPD_FINE is still unqualified, so only one level has results.

### 4.5 Computational selectivity

Not reportable, for two reasons.

1. Policy (b) forbids comparing different metals or species.
2. The model itself does not distinguish Cu, Fe and Ni as bare ions. Their COSMO cavities
   use the same TURBOMOLE default radius (2.223 Å, the same as Ag). In S01, `cu2`, `fe2` and
   `ni2` give −33.362, −33.363 and −33.362 kJ/mol, and their salt values are identical too.
   The neutral MCl₂ forms of Cu and Ni differ by 0.02 kJ/mol.

Any apparent difference between these metals comes from complex geometry, not from
element-specific solvation.

## 5. Formic acid benchmark (accepted, documented)

`for` matches the COSMObase geometry (6.6e-4 Å, comparable to water) but fails the agreed
tolerances: ΔMu is 0.020 kJ/mol against a limit of 0.01, and the σ-profile L1 is 2.9 % against
a limit of 1 %. The area and volume agree to 0.02 %.

* **What is unaffected:** the level's qualification rests on `wat` and `cl`, which pass.
  0.02 kJ/mol is less than 1 % of RT and changes none of the findings.
* **What it does say:** the tolerances were set from water, chloride and sodium. For a
  slightly larger molecule, the project protocol reproduces COSMObase only to about this
  level. The sub-milliångström geometry difference may be enough to move σ segments
  between profile bins.
* **Options:**
  * (a) accept and document;
  * (b) run one TURBOMOLE single point of formic acid on the COSMObase geometry, which
    would separate geometry from protocol.

  Tolerances are not changed after seeing the data.

**Decided 2026-12-04 (user): (a), accepted and documented.** The `for` verdict stays
`fail: mu,sigma_profile` in `benchmarks.csv`, with no change to tolerances, to the policy or to
the validation of `for`. Option (b) is kept for when BIOVIA answers the FINE questions, which
also concern the TURBOMOLE version behind COSMObase.

## 6. Robust and contradictory trends (summary)

**Robust**
* S01 ≈ S02 for every species.
* H₂O₂ is negligible (below RT except Sn(IV) aqua, +3.2 kJ/mol).
* Water effects are strong and ordered by charge.
* Within one charge class, the solvent order is the same for every metal.

**Contradictory**
* S03 versus S01/S02: the order reverses between cationic and anionic forms, and the size
  grows with charge.
* Consequently no metal has a solvent ranking that is independent of its form.

**Not determinable here**
* Metal selectivity (policy, and identical cavities for Cu/Fe/Ni)
* Level dependence (only one level)
* Au and bare Al³⁺
