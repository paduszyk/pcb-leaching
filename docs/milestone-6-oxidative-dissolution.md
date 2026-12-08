# Milestone 6: oxidative dissolution (first pass, 2026-12-08)

Status: **first pass on partial client data.** Started at the user's request (2026-12-08), with
the reference thermochemistry compiled on 2026-12-06 and the client's answers of 2026-12-08.
Inputs still missing are placeholders (`null` in `configs/m6-client-inputs.yaml`); every check
that needs them is reported as "not evaluated". Rerun after the client's next answer:

```bash
uv run python tools/milestone6_margins.py      # writes library/analysis/m6_*.csv
```

No native program is started. Inputs are the extracted COSMO-RS results of `production-mr`
and the three radius-bracket runs (`radius-mr0`, `radius-mr10`, `radius-mrp10`).

## 1. What is computed

For metal M taken to oxidation state z by H₂O₂ in medium S (reported composition, at its
leaching temperature):

```
M(s) + (z/2) H2O2 + z H+ -> M(z+)(dissolved, aqua and chloro forms) + z H2O

eta(M,S)  = E_ox(S) - E'_M(S)                                   V per electron
E_ox(S)   = E0(H2O2/H2O, T) + (RT/2F) ln(a_H2O2 a_H+^2 / a_w^2)
E'_M(S)   = E0(M(z+)/M, T)_aq + [dtr(anchor, W->S) - RT ln alpha_M(S)] / (zF)
alpha_M(S) = 1 + sum_j exp(-dG_j/RT)
dG_j(S)   = -RT ln10 log beta_j,aq + delta_r_solv_plus_ligands_j(S) + n_j RT ln M_w
```

eta > 0 means oxidative dissolution into S is thermodynamically favoured. Code:
`src/pcb_leaching/thermodynamics/oxidative.py`; runner: `tools/milestone6_margins.py`.

| Ingredient | Source |
|---|---|
| E0(M(z+)/M), E0(H₂O₂/H₂O) at 298/333/353 K | `definitions/redox_reference.yaml` ← M6 workbook (NEA, CODATA, NBS, CRC) |
| log beta_n (chloro, I = 0), van 't Hoff where ΔH known | same |
| dtr(anchor): water → medium transfer of the aqua anchor (e.g. [Cu(H₂O)₆]²⁺) | `transfer_gibbs_energies.csv` (COSMO-RS, single ion) |
| delta_r_solv_plus_ligands: medium shift of each anchor → chloro exchange incl. free Cl⁻/water | `reaction_solvation.csv` (Milestone 5) |
| a_H₂O₂ (1 mol/kg aqueous reference), a_w (pure water) | `chemical_potentials.csv` (COSMO-RS, reported composition) |
| a_H+ = 10^-pH | client, operational pH |
| Weights for the score: PCB mass fractions | client |

### Conventions and approximations

* Aqueous standard states on the molality scale. In a medium, metal species use the
  standard state with the same mole fraction as 1 mol/kg in water, so the COSMO-RS
  pseudo-potential transfer is the whole medium term of the anchor. The `n RT ln M_w` term
  puts free chloride on the molality scale of beta_aq.
* **Mixed convention.** The anchor transfer is a COSMO-RS single-ion value; a_H+ is an
  operational glass-electrode pH. Their combination is not convention-free: an unknown offset
  proportional to z remains. It cancels between metals of the same z and enters DES rankings.
  It is reported, not corrected.
* Hydration forms with the same chloride count share one aqueous beta_n. Central value: the
  form the medium favours most; low bracket: the least favoured form; high bracket: chloro
  counts without a beta set to log beta = 0 (gaps listed in the YAML).
* Per metal, the oxidation state with the largest eta per electron is reported (the
  proposal's rule). For Fe this is Fe(II); Fe(III) is also favoured and H₂O₂ oxidises Fe(II).
* Ideal beyond what COSMO-RS gives: no activity coefficients for metal species at finite
  concentration, no kinetics, passivation, transport or H₂O₂ decomposition.
* S03 (malonic acid + glycine/NaOH) uses the production composition hypothesis
  (`neutralization_zwitterion`) and stays provisional.

### Ranges

Each eta is given as P (production) with a range over: the four radius variants, the
hydration-form/gap brackets above, and pH ± 0.3 (assumed uncertainty of the operational pH).

## 2. Results

### 2.1 Oxidant side

| Medium | pH (client) | a_H₂O₂ | a_w | E_ox (V) |
|---|---|---|---|---|
| ChCl:oxalic acid (S01, 353 K) | 1.5 | 0.21 | 0.66 | 1.609 |
| ChCl:malonic acid (S02, 353 K) | 2.0 | 0.26 | 0.64 | 1.578 |
| ChCl:malonic acid + glycine/NaOH (S03, 353 K) | 4.5 | 0.33 | 0.67 | 1.405 |
| ChCl:formic acid (S04, 333 K) | 1.8 | 0.18 | 0.61 | 1.610 |

The glycine/NaOH medium has the weakest oxidant by 173 mV, almost entirely from its higher pH.

### 2.2 Leaching margins (V per electron; P, range; measured efficiency)

| Metal | S01 oxalic | S02 malonic | S03 malonic + gly/NaOH | S04 formic |
|---|---|---|---|---|
| Au | 1.09 (1.01–1.15); 10 % | 1.12 (1.04–1.19); 12 % | 0.80 (0.75–0.85); 12 % | 1.14 (1.05–1.21) |
| Cu | 1.53 (1.51–1.66); 3 %* | 1.53 (1.51–1.68); 75 % | 1.31 (1.29–1.43); 32 % | 1.58 (1.56–1.73) |
| Ag | 1.68 (1.63–1.72); 98 % | 1.72 (1.66–1.76); 100 % | 1.41 (1.37–1.45); 90 % | 1.74 (1.68–1.78) |
| Ni | 1.98 (1.96–2.20); 0.2 %* | 1.97 (1.95–2.22); 96 % | 1.80 (1.77–1.97); 81 % | 2.03 (2.01–2.26) |
| Fe | 2.18 (2.16–2.48); 100 % | 2.16 (2.14–2.50); 84 % | 2.00 (1.98–2.24); 62 % | 2.20 (2.18–2.55) |
| Sn | 2.18 (2.15–2.20); 100 % | 2.20 (2.17–2.22); 100 % | 1.94 (1.92–1.97); 100 % | 2.23 (2.21–2.26) |
| Pb | 2.18 (2.13–2.21); 99 % | 2.19 (2.15–2.23); 100 % | 1.94 (1.91–1.97); 93 % | 2.23 (2.18–2.26) |
| Al | 3.43 (3.41–3.61); 100 % | 3.41 (3.39–3.63); 86 % | 3.25 (3.23–3.38); 84 % | 3.46 (3.44–3.69) |

\* intended oxalate precipitation (client). Formic acid efficiencies not received.
Full table with every oxidation state: `library/analysis/m6_margins.csv`.

Main points:

1. **Every metal is strongly favoured in every medium** (eta ≥ 0.75 V, i.e. ≥ 72 kJ per
   mole of electrons), in every variant and bracket. Thermodynamics does not limit any of the
   measured efficiencies. The differences between metals and media must come from kinetics,
   oxidant consumption and decomposition, passivation or precipitation.
2. **The media matter most for gold.** The medium shifts E' down by 1.1–1.2 V for Au(I),
   0.75–0.9 V for Ag(I) and 0.1–0.5 V for the base metals, mostly through chloro complexes.
   Without them Au would not dissolve (Au⁺/Au lies about 0.1 V above E_ox in chloride-free
   water). Au still has the smallest margin in every medium, which agrees with its 10–12 %
   efficiency being the lowest, but the margin is large, so its limit is most likely kinetic.
3. **Glycine/NaOH lowers every margin by 0.16–0.32 V** (173 mV from the oxidant, the rest from
   weaker chloride complexation). This matches the direction of the measured drop for every
   metal but not its metal-specific size (Cu −43 points, Al −2): a uniform thermodynamic
   penalty cannot explain a selective loss.
4. **The four DES rank S04 ≈ S01 ≈ S02 > S03** for every metal. S01 and S02 differ by less
   than the ranges.

### 2.3 Score

With eta₀ = 0.1 V the proposed score LPI = Σ w tanh(eta/eta₀) is **1.000 for every medium**:
all margins saturate it. It does not discriminate, so `m6_scores.csv` also gives the weighted
mean margin (S04 2.00, S01 1.96, S02 1.95, S03 1.76 V with mass weights) and the bottleneck
metal (Au everywhere). Choosing a replacement is a user decision (Section 4).

### 2.4 Flags

| Flag | Result |
|---|---|
| AgCl, PbCl₂ precipitation | Clear in every medium: chloro complexation keeps the ideal-solution solubility above 1 mol/kg, so no realistic loading saturates them. PbCl₂ Ksp is indicative only. |
| Cu/Ni oxalate (S01) | Not evaluated: oxalic acid pKa1, NiC₂O₄ Ksp, the medium's oxalate activity and S/L are missing. Precipitation is confirmed experimentally. |
| H₂O₂ budget | Not evaluated (S/L missing). Threshold: stoichiometric H₂O₂ needs at least 2.7–4.0 g liquid per g PCB for Cu, Ni, Sn, Ag, Au and Pb, or 7.0–10.2 g/g if Fe(III) and Al are also oxidised by H₂O₂ (S01 is the highest because it has the least H₂O₂). |
| Acid consumption | Not evaluated (S/L missing). |

### 2.5 Checks against the measurements (qualitative)

| Check | Result |
|---|---|
| (a) oxalate flag fires for Cu, Ni in S01 | not evaluated (data gaps) |
| (b) E_ox(S03) < E_ox(S02) | holds in all variants (173 mV) |
| (c) Au has the smallest margin | yes, in every medium |
| (d) rank correlation of eta with efficiency, per medium | S01 ρ = 0.94 (n = 6), S02 0.62 (n = 8), S03 0.50 (n = 8) |

(d) mostly reflects the aqueous E0 order (noble vs base metals), not the solvents, and rests
on single runs; it is reported, not interpreted. Using measured yields as a qualitative check
goes beyond spec §1.1 and was taken as covered by the user's instruction of 2026-12-08 to use
all available data; the scope change should be recorded explicitly.

## 3. Placeholders and what each would change

| Input (configs/m6-client-inputs.yaml) | Used for |
|---|---|
| `solid_to_liquid_g_pcb_per_kg_liquid` | H₂O₂ and acid budgets; leachate concentrations for every precipitation flag |
| `fresh_des_in_second_stage`, `h2o2_dosing` | oxidant budget (two doses or one; decomposition at 353 K) |
| pH temperature (in the email) | E_ox; the pH55 is rated to 60 °C, so 353 K readings may be cooled samples |
| formic acid efficiencies | checks (b)–(d) for S04 |

Data gaps on our side (M6 workbook): Cu(II) β3/β4, all Fe(II), Al and Sn(IV) chloro constants,
Ni β2–β4, Au T-dependence, oxalic acid pKa1 and the oxalate sinks.

## 4. Decisions for the user

1. The score saturates. Options: (a) report the margins and the bottleneck metal only, and
   state that thermodynamics is not limiting; (b) keep a score but with eta₀ of order 1 V,
   which ranks media by margin size without a physical threshold; (c) move the score to a
   kinetic or budget quantity once S/L is known. Recommended: (a).
2. Confirm the §1.1 scope change (qualitative comparison with the client's efficiencies).
3. Whether to close the oxalate gaps (pKa1, NiC₂O₄ Ksp, COSMO-RS oxalate activity), which is
   needed to show that the Cu/Ni precipitation follows from thermodynamics.

## 5. Deviations from the specification

* Spec §9.9 asks for an extensible redox reaction schema. This pass implements the cycle as a
  module and a reference-data file rather than new rows of `reactions.csv`; the reaction
  rows can be added once the approach is accepted.
* The calculation does not add new native jobs; it re-uses Milestone 4–5 outputs.
