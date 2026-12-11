# Milestone 6: oxidative dissolution (2026-12-08, client inputs updated 2026-12-11)

Status: **client inputs of 2026-12-08 and 2026-12-11 applied; user decisions of 2026-12-08
applied.** Started at the user's request (2026-12-08), with the reference thermochemistry
compiled on 2026-12-06. Still missing: per-stage efficiencies (announced, not received), XRD of
the oxalate precipitate, formic acid efficiencies. Rerun after a change to
`configs/m6-client-inputs.yaml`:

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
| Weights for the medium summary: PCB mass fractions | client |
| Oxalic acid pK₁, pK₂ (ΔH, ΔCp); CuC₂O₄, Ag₂C₂O₄ Ksp; Cu, Ni oxalato β | `redox_reference.yaml` (Kettler et al. 1998; NBS; CRC; Baeyens et al. 2003) |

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

### 2.3 Medium summary (no score)

User decision 2026-12-08: report the margins and the bottleneck metal; the proposed score
(Σ w tanh(eta/eta₀)) is dropped because it saturates at 1.000 for every medium.
`m6_medium_summary.csv` gives, per medium, the weighted mean margin (S04 2.00, S01 1.96,
S02 1.95, S03 1.76 V with mass weights) and the bottleneck metal, which is Au everywhere
(0.80 V in S03, 1.09–1.14 V elsewhere).

### 2.4 Flags

| Flag | Result |
|---|---|
| AgCl, PbCl₂ | Clear in every medium: chloro complexation keeps the ideal-solution solubility above 1 mol/kg. PbCl₂ Ksp is indicative only. |
| Oxalate sinks (S01 only) | See 2.5. |
| H₂O₂ budget | Clear in every medium. At the client's liquid-to-solid ratio (29–31 g/g per stage, fresh DES in stage 2) each stage supplies 7.5–11 times the stoichiometric H₂O₂ for Cu, Ni, Sn, Ag, Au and Pb, and 2.9–4.4 times if Fe(III) and Al are also oxidised by H₂O₂ (S01 lowest). H₂O₂ was added once at the start; its decomposition at 353 K, catalysed by dissolved Cu and Fe, is not modelled and could still exhaust it before the end of a stage. |
| Acid consumption | Not evaluated (no acid–base model of the media). |

### 2.5 Oxalate precipitation in the oxalic medium (gap closed 2026-12-08)

Free oxalate: a(C₂O₄²⁻) = a(H₂ox)·K₁K₂/a(H⁺)², with a(H₂ox) from COSMO-RS (neutral oxalic
acid, the medium constituent, on the 1 mol/kg aqueous scale, times the neutral fraction),
pK₁ and pK₂ from Kettler, Wesolowski & Palmer (1998; 1.58 and 4.63 at 353 K with ΔH and ΔCp)
and the client's pH. Result at pH 1.5: a(C₂O₄²⁻) = 6×10⁻⁵ (2×10⁻⁵ to 2×10⁻⁴ for pH ± 0.3).
Aqueous oxalato constants (Cu: NBS β₁, β₂; Ni: β₁ = 5.17, Baeyens et al. 2003) are shifted
to the medium with the computed transfer energies of the complexes (2.5.2).

| Sink | Data | Result (P, pH 1.5) | Measured in S01 |
|---|---|---|---|
| Ag₂C₂O₄ | Ksp NBS, ΔH → 353 K | no precipitation (AgCl₂⁻ etc. keep Ag dissolved) | Ag 98 % leached ✓ |
| PbC₂O₄ | no evaluated Ksp | would need log Ksp < −21 to precipitate (chloro complexation) | Pb 99 % ✓ |
| FeC₂O₄ | no evaluated Ksp | would need log Ksp < −9.6 to −10.6 (Fe(II) only; H₂O₂ makes Fe(III)) | Fe 100 % ✓ |
| CuC₂O₄ | log Ksp −9.354 (NBS = CRC), 298 K value | **does not precipitate** in the central model: Cu chloro complexation (log α = 4.5) keeps it dissolved. Without chloro complexes (oxalato complexes kept, log α 0.36): solubility 0.0055 mol/kg, i.e. about 9 % of the board's Cu at the client's loading of 33 g PCB/kg liquid (S/L 1:30; 7–17 % over pH ± 0.3) | Cu 2.9 % dissolved; 78 % of the Cu in the precipitate (SEM-EDS) ✗/✓ |
| NiC₂O₄ | no evaluated Ksp found | would need log Ksp < −12.1 for 99 % precipitation at 33 g/kg (−11.9 at 50 g/kg; −10.8 at 50 g/kg without chloro complexes); tabulated transition-metal oxalates are near −9 (CuC₂O₄ −9.35, ZnC₂O₄·2H₂O −8.86, CRC) | Ni 0.2 % dissolved; 95 % in the precipitate (SEM-EDS) ✗ |

The positive control is not reproduced by the central model. Cu precipitation follows if
Cu(II) chloro complexation is switched off, and then even the size matches the measurement;
Ni does not precipitate for any plausible Ksp. The likely cause is overestimated
complexation of divalent first-row ions in the medium: aqueous β with ideal free-chloride
molality (about 4.6 mol/kg on the x/M_w scale), the COSMO-RS medium shift, and no long-range
(Debye–Hückel) electrostatics in COSMO-RS. Two other possibilities: the isolated salts are
not CuC₂O₄/NiC₂O₄ but less soluble mixed salts (the client is asked for their composition),
or the operational pH misstates the proton activity (a higher true pH would raise oxalate).

Consequence for the margins: removing Cu chloro complexation lowers eta(Cu) by about 0.16 V
(log α 4.5 at z = 2); all conclusions in 2.2 stand. The chloro α values of Cu, Ni, Fe(II)
and the other divalent ions should be treated as upper bounds.

#### 2.5.1 Long-range electrostatics (Debye–Hückel bracket, 2026-12-08)

COSMO-RS has no long-range ion–ion term, so the hypothesis above was tested by adding one.
Ionic strength from the resolved compositions (cholinium and chloride per kg water; 6.1–6.2
mol/kg in every medium), A(T) from the Malmberg–Maryott permittivity of water (0.569 at 353
K), log γ = −A z² √I / (1 + Bå √I) with Bå = 1.0 (Güntelberg) and 1.5 (extended). γ enters
the free-ion term of E′ and of the sinks, and every complexation constant as
γ(M) γ(Cl)ⁿ / γ(complex). At I ≈ 6 mol/kg this is far outside the validity of any
Debye–Hückel form: it is a bracket on the size of the missing term, not a correction to
adopt. Output: `library/analysis/m6_dh_sensitivity.csv` (all four radius variants; the table
uses the computed oxalato transfers of 2.5.2).

| Quantity (P, S01, pH 1.5) | No correction | Güntelberg | Extended |
|---|---|---|---|
| log α Cu chloro | 4.53 | 2.12 | 2.75 |
| CuC₂O₄ solubility, central (mol/kg liquid) | 1.9×10² | 14 | 23 |
| CuC₂O₄ solubility without chloro complexes | 0.0055 | 0.10 | 0.041 |
| NiC₂O₄: log Ksp needed for 99 % precipitation at 50 g/kg | −11.9 | −12.5 | −12.2 |
| Lowest margin over all metals, media, variants (V) | 0.76 | 0.74 | 0.74 |

Result: the correction does **not** explain the oxalate mismatch. It lowers the Cu chloro α
by 1.8–2.4 log units, but it also lowers the free Cu²⁺ activity (γ ≈ 10⁻¹·⁶), so the net
fall in CuC₂O₄ solubility is only about one order of magnitude, and the case without
chloro complexes moves away from the measurement. Ni stays unexplained. Margins move by
−0.03 to +0.11 V (largest for Sn(IV) in the malonic medium); every conclusion in 2.2 stands.
What is left after the native runs (2.5.2): the composition of the isolated salts and the
proton activity (client questions), and the Cu chloro complexation itself.

#### 2.5.2 Native oxalato runs (2026-12-08)

TURBOMOLE BP_TZVP → BP_TZVP_MR and COSMOtherm runs `m6-oxalate-qualification` and
`m6-oxalate` (user, on the workstation). Geometries: [Cu(ox)(H₂O)₂] and [Cu(ox)₂]²⁻ square
planar (Cu–O 1.94–2.02 Å), [Ni(ox)(H₂O)₄] octahedral (Ni–O 2.01–2.13 Å), chelates intact.
Qualification: ox, hoxa and both Cu complexes validated (Cu complexes scope
relative_same_species, like the other Cu species); the 89 earlier BP_TZVP_MR files keep their
status. [Ni(ox)(H₂O)₄] is unverified (extreme sigma, no policy decision), so it was blocked
from the production run; its transfer is taken from the qualification run and labelled
diagnostic. Every transfer energy shared with production-mr is reproduced exactly (979
values, difference 0.000 kJ/mol).

Transfer from water (kJ/mol, S01 at 353 K): [Cu(H₂O)₆]²⁺ −18.8, [Cu(ox)(H₂O)₂] −5.1,
[Cu(ox)₂]²⁻ +8.2; [Ni(H₂O)₆]²⁺ −20.1, [Ni(ox)(H₂O)₄] −0.2 (diagnostic); C₂O₄²⁻ +10.3,
HC₂O₄⁻ +4.3. The medium favours the aqua ions much more than their oxalato complexes, so
oxalato complexation in the medium is weaker than in water: log α(oxalato) falls from 1.54 to
0.36 for Cu and from 1.0 to 0.01 for Ni (P, pH 1.5). Used for variant P only; the radius
variants keep the earlier assumption (complex transfer = aqua ion).

Effect: the case without chloro complexes now gives 9 % of the Cu dissolved at the client's
loading of 33 g/kg (7–17 % over pH ± 0.3) against the measured 2.9 %, a factor of about 3. The central model still keeps
Cu in solution (CuC₂O₄ solubility 1.9×10² mol/kg) because of the chloro complexation; Ni
still needs log Ksp < −12.1 (at 33 g/kg). The remaining mismatch therefore sits in the Cu(II)/Ni(II)
chloro complexation in the medium (aqueous β applied at about 4.6 mol/kg free chloride, with
the COSMO-RS shift), not in the oxalate side. The margins (2.2) do not use oxalato complexes
and are unchanged.

### 2.6 Checks against the measurements (qualitative; scope change confirmed)

Scope change recorded: the user confirmed on 2026-12-08 that the client's efficiencies may be
used as a qualitative external check (amends spec §1.1 for Milestone 6). No fitting.

| Check | Result |
|---|---|
| (a) oxalate flag fires for Cu, Ni in S01 | no in the central model (2.5); Cu yes without chloro complexation |
| (b) E_ox(S03) < E_ox(S02) | holds in all variants (173 mV) |
| (c) Au has the smallest margin | yes, in every medium |
| (d) rank correlation of eta with efficiency, per medium | S01 ρ = 0.94 (n = 6), S02 0.62 (n = 8), S03 0.50 (n = 8) |

(d) mostly reflects the aqueous E0 order (noble vs base metals), not the solvents, and rests
on single runs; it is reported, not interpreted.

## 3. Client inputs (2026-12-08 and 2026-12-11) and what is still open

| Input (configs/m6-client-inputs.yaml) | Value | Used for |
|---|---|---|
| `liquid_to_solid_g_per_g` | S01 30/30, S02 31/31, S03 31/29, S04 31/30 g/g (stage 1/2) | H₂O₂ budget, precipitation thresholds (highest loading of the two stages) |
| `fresh_des_in_second_stage` | yes | each stage is an independent batch with fresh oxidant |
| `h2o2_dosing` | single dose at the start, below the final temperature | H₂O₂ budget (2.4) |
| pH conditions | read at 58–59 °C (formic: in the reactor at 60 °C); calibration 4.01/7.01 | E_ox and free oxalate, used at 353 K unchanged; the ± 0.3 band covers the 332 → 353 K shift of the acid equilibria (oxalic pK₁ +0.10, pK₂ +0.16, so the pH of S01 at 353 K is probably about 0.1 higher) and readings below the lowest buffer |
| `oxalate_precipitate_recovery_percent` | Ni 95 %, Cu 78 % (SEM-EDS, preliminary; no XRD) | positive control of 2.5 |
| `efficiency_stage_percent` | wyniki.xlsx (2026-12-11); stage 1 carries most of every metal, stage 2 adds 31 % Fe and 28 % Ag in S01 | qualitative only; Cu in S01 stays at 2.0 % and 0.9 % even with fresh DES, consistent with precipitation in each stage |
| `au_at_reporting_limit` | Au reads 0.5 mg/kg in all six leachates | Au efficiencies (10–12 %) are upper bounds, not a medium-independent yield; check (c) and the Au interpretation are weakened accordingly |
| oxalate XRD, formic ICP-OES | pending at the client | phase of the solid; checks (b)–(d) for S04 |

The workbook's liquid masses (S01: 328 g in stage 1, 189 g in stage 2, for 12.0 g of board)
are below the 1:30 ratio (360 g); they are probably the recovered leachate masses. The checks use
the stated ratio.

The SEM-EDS balance (78 % of the Cu in the precipitate, 2.9 % dissolved) leaves about 19 % of
the Cu unaccounted for, within the EDS uncertainty or as unleached metal in the residue.

Remaining data gaps: Cu(II) β3/β4, all Fe(II), Al and Sn(IV) chloro constants, Ni β2–β4, Au
T-dependence, NiC₂O₄/FeC₂O₄/PbC₂O₄ Ksp (none critically evaluated found), oxalato constants
for Fe, Al, Pb.

## 4. Decisions (2026-12-08)

1. Score: dropped; margins and the bottleneck metal are reported (user).
2. §1.1 scope change for qualitative comparison with the efficiencies: confirmed (user).
3. Oxalate gaps: closed as far as published data allow (2.5); see open question below.

4. Oxalate follow-up: Debye–Hückel bracket (2.5.1), then native runs of the oxalato
   complexes (user, 2026-12-08; run on the workstation, results in 2.5.2).

### Native runs for the oxalato complexes (done 2026-12-08)

Species: `ox`, `hoxa`, `cu2_1_ox_2_wat` [Cu(ox)(H₂O)₂], `cu2_2_ox` [Cu(ox)₂]²⁻,
`ni2_1_ox_4_wat` [Ni(ox)(H₂O)₄]. Seeds: the structure generator now builds oxalate as an
O,O′-chelate on a cis pair of sites (`structures/complexes.py`; seed M–O distances Cu 1.95 Å,
Ni 2.05 Å in `metal_ligand_distances.csv`). Fe, Al, Pb and Sn oxalato complexes stay blocked
(no seed distance) until needed.

Configs: `configs/m6-oxalate-qualification.yaml` (production-mr-qualification plus the five
species; BP_TZVP enabled only because the BP_TZVP_MR optimization starts from the BP_TZVP
geometry) and `configs/m6-oxalate.yaml` (production-mr plus the five species). The
qualification run carries every BP_TZVP_MR species because `library qualify` keeps one run's
evidence.

```
S=(--species ox --species hoxa --species cu2_1_ox_2_wat --species cu2_2_ox --species ni2_1_ox_4_wat)  # zsh array; in bash use "${S[@]}"
uv run pcb-leaching library build $S
uv run pcb-leaching turbomole plan m6-oxalate-qualification $S          # dry; check nothing else is planned
uv run pcb-leaching turbomole prepare m6-oxalate-qualification $S --level BP_TZVP
uv run pcb-leaching turbomole run m6-oxalate-qualification $S --level BP_TZVP --workers 4
uv run pcb-leaching turbomole collect m6-oxalate-qualification $S
uv run pcb-leaching turbomole prepare m6-oxalate-qualification $S --level BP_TZVP_MR
uv run pcb-leaching turbomole run m6-oxalate-qualification $S --level BP_TZVP_MR --workers 4
uv run pcb-leaching turbomole collect m6-oxalate-qualification $S
uv run pcb-leaching cosmo-rs prepare m6-oxalate-qualification --level BP_TZVP_MR
uv run pcb-leaching cosmo-rs run m6-oxalate-qualification --level BP_TZVP_MR --workers 4
uv run pcb-leaching library qualify m6-oxalate-qualification
uv run pcb-leaching cosmo-rs prepare m6-oxalate
uv run pcb-leaching cosmo-rs run m6-oxalate --workers 4
uv run pcb-leaching cosmo-rs extract m6-oxalate
```

Check after `library qualify`: the 89 previously validated BP_TZVP_MR files are still
validated. Then rerun `tools/milestone6_margins.py`: for variant P it adds the transfer
energies of species missing from production-mr from `runs/m6-oxalate` when that run is
extracted, and uses a complex's own medium transfer once present (the `oxalato_basis` column
of `m6_flags.csv` says which basis was used).

## 5. Deviations from the specification

* Spec §9.9 asks for an extensible redox reaction schema. This pass implements the cycle as a
  module and a reference-data file rather than new rows of `reactions.csv`; the reaction
  rows can be added once the approach is accepted.
* The calculation does not add new native jobs; it re-uses Milestone 4–5 outputs.
