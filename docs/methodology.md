# Methodology (initial scope)

This document is a summary. The governing source is the PCB Leaching development
specification v1.0.

## What is computed

* **Fixed-species affinity.** Finite infinite-dilution chemical-potential descriptors of each
  predefined metal species in each compatible DES composition and in a reference medium
  (water by default). Solvents are compared for the *same* solute, temperature,
  parameterization and convention.
* **Electroneutral salt descriptors.** One metal atom per formula unit. Cations are balanced
  with chloride and anions with choline (`salts.csv`). These are bookkeeping definitions, not
  claims about solid salts or ion pairing.
* **Transfer quantities** relative to the reference medium, matched water/H2O2 effects
  (dry → hydrated → peroxide), and sigma profiles/potentials for interpretation.
* **Optional:** balanced complexation and ligand-exchange contributions (`reactions.csv`,
  all opt-in).

## What is not computed or claimed

* Equilibrium speciation, oxidative dissolution, leaching percentages, kinetics, mass
  transfer, precipitation or passivation. Redox is deferred.
* Absolute chemical potentials of *different* species compared as if they were populations.
* Single-ion results are convention-dependent and are labeled as such.
* No measured leaching yields are ingested or correlated.

## Key distinctions

| Concept | Distinction |
|---|---|
| COSMO vs COSMO-RS | COSMO is the quantum-chemical conductor-screening calculation that produces the surface (`.cosmo`). COSMO-RS (COSMOtherm) is the statistical thermodynamics built on it. |
| Single structure vs ensemble | One selected valid optimized structure per species and level. No conformer ensembles or Boltzmann averaging. This is a declared screening approximation. |
| Coordination vs statistical interaction | Explicit metal–ligand complexes are separate species. Statistical hydrogen bonding is handled by COSMO-RS. |
| Predefined vs equilibrium species | Each complex is screened independently as a hypothesis. Its presence or population is not predicted. |
| Physical solvation vs dissolution | Lower affinity descriptors do not give a solubility without solid-phase and speciation data. |

## Built-in definitions

* **Species:** 126 in total. That is 11 solvent/formulation constituents, 8 optional
  acid/base species, 11 bare ions (reference models), 75 core chloride/aqua/mixed complexes,
  and 21 optional organic-ligand complexes. Charge, elemental counts, coordination number
  (donor count) and candidate multiplicities are explicit. Multiplicities are hypotheses to
  test, not ground states.
* **Formulations:** S01 (oxalic acid dihydrate, 1:1), S02 (malonic acid, 1:1), S03 (malonic
  acid + glycine + NaOH) and S04 (formic acid, 1:2). Reported wt% values are kept literally.
  Resolution uses a **provisional** 100 g total-mass basis that requires explicit opt-in for
  production. No H2O2 carrier water is added. The S01 dihydrate is split into oxalic acid
  plus two waters. The implied total water (40.51 wt%) is flagged against the reported
  40.58 wt%.
* **S03** stays blocked until a composition hypothesis is chosen. The available scenarios are
  formal reagents (blocked), neutralization with zwitterionic glycine, and neutralization
  with neutral glycine.
* **Why metal–HBD and peroxide complexes are deferred:** explicit organic coordination is a
  separate chemical problem that needs justification for specific species. Metal–peroxide
  species belong to redox chemistry, which is outside the initial scope.

## Compatibility gate

No TURBOMOLE-generated file enters production until its exact protocol is qualified against
the exact installed CTD and passes a native COSMOtherm probe (spec Section 5.5). Successful
convergence, an existing file or a readable file is never enough. See
[`calculation-protocols.md`](calculation-protocols.md).
