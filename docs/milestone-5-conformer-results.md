# Milestone 5, item 3: conformer-ensemble test for malonic acid

Run `mal-conformer-test` (purpose qualification, all results diagnostic), 2026-12-04,
compared with the production run `initial-screening`. Only `mal` differs: the COSMOconf
conformer set replaces the library single structure. BP_TZVP; RT = 2.94 kJ/mol at 353.15 K.

## Input

* **COSMOconf template:** `BP-TZVP-COSMO+GAS_18`. It produced four conformers, `mal_c0`–`mal_c3`,
  in `library/conformers/BP_TZVP/mal/`.
* **Protocol check:** all four have the same program line (ridft, b-p, def-TZVP), the same
  `$cosmo` settings and the same radii as the library `mal.cosmo`. Only the `.cosmo` files
  are used. COSMOtherm reads `.energy` files only with `Efile`/`ef`, which are not given.
* **The library structure is not one of the conformers** (geometry Δ 0.67–1.56 Å).

  | Conformer | COSMO energy vs library structure, kJ/mol | Area, Å² |
  |---|---:|---:|
  | `mal_c0` | −12.05 | 436.7 |
  | `mal_c1` | −3.34 | 449.5 |
  | `mal_c2` | −1.75 | 448.9 |
  | `mal_c3` | +5.36 | 448.2 |
  | library `mal.cosmo` | 0 | 450.5 |

  The compact, lowest conformer is probably an intramolecular H-bond.
* **Native input:** one conformer block (manual 2.2.1.3). The output confirms "compound 2,
  conformer 1–4". All 1408 `.out`/`.tab` pairs and 780 salt reconstructions agree. No
  unclassified messages.
* **One diagnostic flag:** the `mal` probe's σ-profile sum (122.28) differs from the area
  check value (123.31) by 0.8 %, above the 0.5 % tolerance. That check was written for
  single files, and how it applies to conformer-averaged profiles is unverified. No profile
  is used in the comparison below.

## Result

| Quantity | Rows | Largest change | Changes > RT |
|---|---:|---:|---:|
| Transfer from water, all species and media | 880 | 2.82 kJ/mol | 0 |
| — media without `mal` (S01, S04) | | ≤ 0.01 | 0 |
| — `mal` itself | 11 | 2.49 | 0 |
| Exchange ΔΔ_r,solv | 572 | 5.77 | 33 |
| Exchange ΔΔ_r,solv + ligand term | 416 | 5.77 | 28 |

* **Where the changes exceed RT:** every exchange row above RT is in an S02 medium
  (`reported` 15, `B_water` 13), where malonic acid is the hydrogen-bond donor. All of them
  are negative, so the ensemble makes S02 favour the chloro complexes more.
* **The mechanism is chloride.** In S02 its μ* rises by 0.88 kJ/mol (0.80 in B_water, 0.34 in
  S03), and water changes by −0.07. Chloride enters with ν = −n, so 4–6 chlorides multiply
  a sub-RT shift past RT: `sn4_6_cl` −5.8, `sn4_5_cl` −4.4, `pb2_4_cl` −4.1, `cu2_4_cl`
  −3.8 kJ/mol. The metal species themselves move by ≤ 2.8 kJ/mol.
* **Qualitative conclusions are unchanged.** The order S02 < S01 < S03 still holds for all 48
  production chloride exchanges. The S01−S02 gap widens from 1.4–8.2 (median 3.6) to
  2.0–13.9 kJ/mol (median 4.8). S03−S02 is 8.0–71.4 kJ/mol.

## Decision (plan, item 3)

The decision rule ("every change below RT, otherwise extend") is **not met** for the exchange
reactions, though it is met for every per-species transfer value. As the plan says, the
ensembles are extended to the other flexible medium constituents:

* **choline (`ch`)**, which is in every DES, so it can also move S01 and S04;
* **hydrogen malonate (`hmal`)** and **glycine zwitterion (`glyzw`)**, both in S03.

Until then:

* The **direction and order** of the medium effects on exchange equilibria are robust to
  the malonic acid conformer treatment.
* **S02 magnitudes** carry an uncertainty of about ±6 kJ/mol for exchanges of four or more
  chlorides.
* Adopting ensembles in production would need the conformer files qualified (probe and
  message rules per file). That is a later step, once all constituent ensembles are in hand.

# Extension: all flexible medium constituents (run `ensemble-test`, 2026-12-05)

The malonic acid test did not meet the decision rule, so the ensembles were extended, as
the plan says. Run `ensemble-test` (qualification, diagnostic) is compared with
`initial-screening`. All COSMOconf files (template `BP-TZVP-COSMO+GAS_18`) have the same
protocol settings and charges as the library files.

| Constituent | COSMOconf result | Lowest conformer vs library structure |
|---|---|---|
| `mal` | 4 conformers | −12.1 kJ/mol |
| `ch` | 2 conformers | c0 is the library structure (0.02 Å, +0.13 kJ/mol); c1 +5.9 |
| `hmal` | 3 conformers | **−39.9 kJ/mol**, compact (427 vs 443 Å²): the intramolecular H-bond |
| `glyzw` | 1 conformer, used as a replacement structure | −5.6 kJ/mol, 0.73 Å |

**Checks:** all 1408 `.out`/`.tab` pairs and 780 salt reconstructions agree, and there are no
unclassified messages. The native output confirms each block, for example `hmal` as
compound 5 with conformers 1–3. The σ-profile area check now handles conformer sets: each
conformer's profile is checked against its own COSMO area, and all match. The 0.8 % flag of
the first run was an extractor artefact: it compared c0's profile with the
conformer-averaged area.

## Changes against single structures

**Transfer values from water** (RT = 2.94 kJ/mol):

| Medium | Metal species | Change, kJ/mol | > RT |
|---|---:|---|---:|
| S01 | 204 | −1.1 to +1.1 | 0 |
| S04 | 204 | −0.9 to +1.0 | 0 |
| S02 | 204 | −3.7 to +0.8 | 7 |
| S03 | 136 | −1.3 to +38.0 | 27 |

In S03 reported, the change grows with charge:

| Charge | Change, kJ/mol |
|---|---|
| −2 to 0 | ≤ 1.3 |
| +1 | up to 2.6 |
| +2 | up to 6.9 |
| +3 | 3.8–17.7 |
| +4 (`sn4_6_wat`) | 37.3 |

The compact, internally H-bonded hydrogen malonate solvates highly charged cations far less
than the open library structure did.

**Exchange contributions** (ΔΔ_r,solv + ligand term): 112 of 416 rows change by more than RT.

| Medium | Change, kJ/mol |
|---|---|
| S01 | −0.1 to +0.5 |
| S04 | −0.1 to +0.5 |
| S02 | −5.5 to +0.3 (mainly the malonic acid effect) |
| S03 | −43.5 to −1.2: every chloride exchange becomes less unfavourable |

## Which conclusions hold

The variants compared are single structures, the malonic acid ensemble, all ensembles, and
the second S03 hypothesis.

**Robust in every variant**

* **S02 is the real medium most favourable to chloro complexes:** 48/48 chloride exchanges
  in every variant.
* **S03 is the least favourable:** 47/48 with all ensembles. The exception is
  `fe3_1_cl_5_wat`, where S03 − S01 = −1.06 kJ/mol, a tie. With all ensembles, S03 − S02 is
  0.9–29.7 kJ/mol (median 13.4), against 7.6–67.7 (median 19.6) with single structures.
* **Anionic chloro complexes are favoured over pure water** in S01, S02 and S04: 57/57.
* **Cations do best in S03, apart from ties.** Bare `fe3` moves to S02 (+3.96 kJ/mol).

**Not robust (revised)**

* **"Anions do best in S01" (Milestone 4)** was never resolved. Every anion's S01 − S02
  margin is below 2.1 kJ/mol, before and after, and 13 of 19 change sign with the ensembles.
  Corrected statement: anions do equally well in S01 and S02.
* **The size of the S03 effects** depends on the conformer treatment (up to 38 kJ/mol for
  transfers and 44 for exchanges) and on the composition hypothesis (up to 13). S03 numbers
  are qualitative only.

## Decision

The decision rule is not met (single structures are not adequate in S02 or S03). All the
flexible constituents now have ensembles, so the plan's extension is complete.

* **Recommendation:** the ensembles are lower in energy and physically more sound, so adopt
  them for the medium constituents in production.
* **That needs qualification of the conformer files.** Each file needs a probe and the
  message rules. The pipeline also needs to support qualifying conformer sets in the library
  and compatibility matrix, which it doesn't yet.
* **Until then,** conclusions are stated at the robustness level above.
