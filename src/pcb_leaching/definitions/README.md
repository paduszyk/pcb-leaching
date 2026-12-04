# Built-in curated definitions

Normative initial inventory from *PCB Leaching — Complete development specification v1.0*
(Sections 4.3–4.7, 6.1–6.2 and 9.8.1), materialized as explicit, version-controlled tables.

| File | Contents |
|---|---|
| `species.csv` | 126 species: 11 solvent/formulation, 8 optional acid/base, 11 bare ions, 75 core and 21 optional organic metal complexes. Elemental counts, charge, ligand counts, coordination number (donor count), candidate multiplicities and starting-geometry labels are explicit columns. |
| `collections.csv` | Collection roles and default enablement. `metal_peroxide_complexes` is deferred and empty. |
| `ligands.csv` | Ligand formulas, charges and denticities used for complex validation. |
| `salts.csv` | 107 one-metal electroneutral salt descriptors (Section 4.7). |
| `reactions.csv` | 138 signed stoichiometric reactions (Section 9.8.1); all opt-in. |
| `reactions_extensions.csv` | 35 user-defined exchange reactions (Milestone 5, spec 9.8): pure chloro complexes and other hydration numbers, each from the metal's aqua reference used in Section 9.8.1; role `core extension`, opt-in. The spec inventory above is unchanged. |
| `formulations.yaml` | Four reported formulations, recipe formula units, provisional mass basis and S03 scenarios. |
| `atomic_weights.csv` | Versioned atomic-weight and atomic-number table. |

Multi-valued fields use `;` (`key:value;key:value`). Multiplicities are listed in spec order
and are starting hypotheses, not verified ground states. Geometry labels are proposed
initial arrangements, not optimized structures. `model_flags` are modeling cautions from the
specification text, not validation results.

The package validates these files independently (`pcb-leaching library validate`): composition
is never inferred from IDs at runtime; the ID is cross-checked against the explicit columns.
Changes must be recorded in Git and must not silently expand the default library.
