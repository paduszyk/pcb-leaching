# Milestone 5, item 2: S03 composition-hypothesis sensitivity

Run `initial-screening-s03-glycine`, 2026-12-04, BP_TZVP. It covers S03 only (`reported` and
`B_water`) under the alternative hypothesis `neutralization_neutral_glycine`, with neutral
glycine `gly` in place of the zwitterion `glyzw`. It is compared with the production run
`initial-screening` (selected hypothesis `neutralization_zwitterion`). S01 and S02 values
are taken from production. RT = 2.94 kJ/mol at 353.15 K.

## Result

**S03 transfer values of the 68 metal species** change by −1.9 to +7.3 kJ/mol (median +0.5).
The change grows with positive charge:

| Charge | Change, kJ/mol |
|---|---|
| −2 | +1.5 to +2.1 |
| −1 to +1 | −1.9 to +0.8 |
| +2 | +0.8 to +2.4 |
| +3 | +2.0 to +5.4 |
| +4 (`sn4_6_wat`) | +7.3 |

With the zwitterion absent, S03 favours highly charged cations less.

**Which real medium is most favourable** (S01, S02 reported; S03 under the alternative):

| Forms | Most favourable | Change vs the zwitterion hypothesis |
|---|---|---|
| anions | S01 in 19/19 | unchanged |
| neutral forms | S02 in 17/17 | unchanged |
| cations | S03 in 28/32 | was 31/32 |

The four cations that move to S02 are the bare ions `cu2`, `fe2`, `ni2` (S03 − S02 = +0.58)
and `fe3` (+1.15). These margins are below RT, so they are ties, and bare ions are the least
element-specific species (shared 2.223 Å cavity for Cu/Fe/Ni).

**Exchange reactions** (ΔΔ_r,solv + ligand term, 48 production chloride exchanges):

* **The order S02 < S01 < S03 holds in 48/48.**
* **S03 − S02** is 5.6–56.5 kJ/mol (median 15.1), against 7.6–67.7 (median 19.6) under the
  zwitterion hypothesis.
* **Every exchange is less disfavoured in S03** under the alternative, by 0.8–12.7 kJ/mol.

## Conclusion

The S03 conclusions that hold under both composition hypotheses are:

* S03 is the medium least favourable to chloro complexes, for every metal and every chloride
  exchange.
* Anionic forms do best in S01 and neutral forms in S02.
* Cations do best in S03, except the bare M(II)/M(III) ions, which tie with S02.

The size of the S03 effect depends on the hypothesis, by up to 13 kJ/mol for exchanges and
7 kJ/mol for transfers. Magnitudes for S03 stay provisional.
