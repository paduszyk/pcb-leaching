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
