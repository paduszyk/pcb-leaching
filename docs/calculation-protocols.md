# Calculation protocols: registry status

Every protocol is **unverified**. Nothing in this file is a tested recipe. The installed BIOVIA
TURBOMOLE/TmoleX and COSMOtherm 2026 manuals, templates and native outputs are authoritative.
Amsterdam Modeling Suite COSMO-RS documentation must not be used for COSMOtherm syntax.

## Target parameterizations

| Level | Candidate CTD | Protocol family to verify | Status |
|---|---|---|---|
| `BP_TZVP` | `BP_TZVP_26.ctd` | BP86 / (def-)TZVP COSMO geometry and final conductor calculation | unverified; **first qualification target** |
| `BP_SVP_AM1` | `BP_SVP_AM1_26.ctd` | AM1/COSMO geometry → BP/SVP COSMO single point | unverified; **blocked** unless the AM1 step can be done with the TURBOMOLE-only backend or the vendor explicitly approves an alternative |
| `BP_TZVPD_FINE` | `BP_TZVPD_FINE_26.ctd` | BP/def2-TZVPD FINE-cavity single point, commonly on a BP/TZVP COSMO geometry | unverified; opt-in only |

Candidate TmoleX protocol names are `BP-TZVP-COSMO-CART`, `BP-TZVP-COSMO-SP` and
`BP-TZVPD-FINE-COSMO-SP`. They are names to look up, not driver arguments to guess.

## Verification checklist (Milestone 1)

For each target CTD:

1. Find the installed manuals, the `calculate` driver usage and examples, and the TmoleX
   templates. Record versions and paths in `development-notes.md`.
2. Confirm the CTD file name, SHA-256 and release (`doctor --json`).
3. Generate or locate a trusted native reference `control`/`coord` and its output. Record the
   functional, RI settings, orbital/auxiliary basis (def vs def2), ECPs with core electron
   counts, cavity radii and their source, surface discretization, outlying-charge and energy
   corrections, convergence thresholds, and required companion files such as `.energy`.
4. Check element coverage in the CTD for H, C, N, O, Cl, Na, Al, Fe, Ni, Cu, Ag, Sn, Au and Pb,
   separately from basis/ECP coverage and from COSMO radii. Copper support may be missing.
5. Decide whether the protocol can be reproduced with the native driver or TURBOMOLE modules.
   If it cannot, mark it blocked rather than substituting another protocol.

## COSMOtherm native modes to verify (Milestone 2)

Single-species affinity, IDAC (reference state for ions), native salt screening
(stoichiometry, shared counterions, normalization), component activity, sigma profile, sigma
potential, mixture properties and the optional reaction mode. Each needs a source
manual/section, a keyword template, expected TAB headers and units, and a pilot fixture
before it can be used.
