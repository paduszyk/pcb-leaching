"""Thermodynamic leaching margin for oxidative dissolution (Milestone 6).

For metal M oxidised to state z by H2O2 in medium S at temperature T:

    M(s) + (z/2) H2O2 + z H+  ->  M(z+)(dissolved, all chloro/aqua forms) + z H2O

    eta(M, S) = E_ox(S) - E'_M(S)                         (V per electron)
    E_ox(S)   = E0(H2O2/H2O, T) + (RT/2F) ln(a_H2O2 a_H+^2 / a_w^2)
    E'_M(S)   = E0(M(z+)/M, T)_aq + [dtr(anchor, W->S) - RT ln alpha_M(S)] / (zF)
    alpha_M(S) = 1 + sum_j exp(-dG_j(S)/RT)
    dG_j(S)   = -RT ln(10) log10 beta_j,aq + delta_r_solv_plus_ligands_j(S) + n_j RT ln(M_w)

eta > 0 means oxidative dissolution into S is favoured; dG per mole of metal = -zF eta.

Conventions and approximations (see docs/milestone-6-plan.md):

* Aqueous standard state on the molality scale; in the medium the metal species use the
  standard state with the same mole fraction as 1 mol/kg in water (x = M_w), so the COSMO-RS
  pseudo-chemical-potential transfer dtr is the whole medium term for the anchor.
* ``delta_r_solv_plus_ligands`` is the Milestone 5 column: medium-minus-water solvation of the
  exchange reaction plus RT sum nu ln x of free chloride and water in the medium. The
  ``n RT ln M_w`` term converts free chloride from the mole-fraction to the molality scale on
  which beta_aq is defined.
* The anchor transfer is a single-ion COSMO-RS quantity and a_H+ is the client's operational
  pH; their combination is not convention-free. The unknown offset is proportional to z, so
  it cancels in comparisons between metals of equal z and enters DES rankings. Reported as a
  reliability caveat, not corrected.
* Activity coefficients beyond those COSMO-RS gives (metal species at infinite dilution) are
  1. No kinetics, transport, passivation or oxidant decomposition.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping

R_KJ = 8.314462618e-3  # kJ/(mol K)
F_KJ_PER_V = 96.48533212  # kJ/(mol V)
LN10 = math.log(10.0)


def rt(temperature_k: float) -> float:
    """RT in kJ/mol."""
    return R_KJ * temperature_k


def value_at(table: Mapping[float, float] | None, temperature_k: float) -> tuple[float, bool]:
    """Value at T from a {T: value} table: exact match if present, else the 298.15 K value.

    Returns (value, t_corrected). Raises KeyError if the table is empty or has neither.
    """
    if not table:
        raise KeyError("empty table")
    by_t = {round(float(t), 2): float(v) for t, v in table.items()}
    key = round(temperature_k, 2)
    if key in by_t:
        return by_t[key], True
    if 298.15 in by_t:
        return by_t[298.15], False
    raise KeyError(f"no value at {temperature_k} K or 298.15 K")


def van_t_hoff(log_k_298: float, dh_kj_mol: float | None, temperature_k: float) -> float:
    """log10 K at T with constant reaction enthalpy (dCp = 0). dh None: no correction."""
    if dh_kj_mol is None:
        return log_k_298
    return log_k_298 - dh_kj_mol / (R_KJ * LN10) * (1.0 / temperature_k - 1.0 / 298.15)


def activity_from_mu(
    mu_pseudo_medium: float,
    x_medium: float,
    mu_pseudo_reference: float,
    temperature_k: float,
    *,
    molal_reference: bool,
    molar_mass_water: float = 0.018015,
) -> float:
    """Activity of a medium constituent on an aqueous scale from COSMO-RS pseudo potentials.

    molal_reference=False: reference is the pure liquid (water).
    molal_reference=True: reference is the ideal 1 mol/kg aqueous solution, whose pseudo
    potential is the infinite-dilution value in water and whose mole fraction is M_w.
    """
    if x_medium <= 0:
        raise ValueError("constituent absent from the medium")
    ln_a = (mu_pseudo_medium - mu_pseudo_reference) / rt(temperature_k) + math.log(x_medium)
    if molal_reference:
        ln_a -= math.log(molar_mass_water)
    return math.exp(ln_a)


def oxidant_potential(
    e0_v: float, temperature_k: float, a_h2o2: float, ph: float, a_water: float
) -> float:
    """E of H2O2 + 2H+ + 2e- = 2H2O in the medium (V)."""
    ln_q = math.log(a_h2o2) - 2.0 * ph * LN10 - 2.0 * math.log(a_water)
    return e0_v + rt(temperature_k) / (2.0 * F_KJ_PER_V) * ln_q


def exchange_gibbs(
    log_beta_aq: float,
    delta_r_solv_plus_ligands: float,
    n_cl: int,
    temperature_k: float,
    molar_mass_water: float = 0.018015,
) -> float:
    """Gibbs energy (kJ/mol) of anchor + n Cl- -> complex in the medium at unit species ratio."""
    r = rt(temperature_k)
    return (
        -r * LN10 * log_beta_aq + delta_r_solv_plus_ligands + n_cl * r * math.log(molar_mass_water)
    )


def side_reaction_coefficient(exchange_gibbs_kj: Iterable[float], temperature_k: float) -> float:
    """alpha = 1 + sum exp(-dG_j/RT): total dissolved metal per free anchor."""
    r = rt(temperature_k)
    return 1.0 + sum(math.exp(-g / r) for g in exchange_gibbs_kj)


def formal_potential(
    e0_aq_v: float, transfer_anchor_kj: float, alpha: float, z: int, temperature_k: float
) -> float:
    """E'(M(z+)/M) in the medium (V): aqueous E0 shifted by the medium terms."""
    dg_eff = transfer_anchor_kj - rt(temperature_k) * math.log(alpha)
    return e0_aq_v + dg_eff / (z * F_KJ_PER_V)


def leaching_score(etas: Mapping[str, float], weights: Mapping[str, float], eta0_v: float) -> float:
    """LPI = sum_M w_M tanh(eta_M / eta0), over metals present in both mappings.

    Weights are renormalised to sum to 1 over the metals that have an eta.
    """
    common = [m for m in weights if m in etas and etas[m] is not None]
    total = sum(weights[m] for m in common)
    if total <= 0:
        raise ValueError("no weighted metal has a margin")
    return sum(weights[m] / total * math.tanh(etas[m] / eta0_v) for m in common)


def sink_solubility_molal(
    log_ksp: float,
    salt_transfer_kj: float,
    n_cl: int,
    x_cl: float,
    alpha: float,
    temperature_k: float,
    molar_mass_water: float = 0.018015,
) -> float:
    """Total dissolved metal (mol per kg-water-equivalent) in equilibrium with MCl_n(s).

    ln m_M,free = ln Ksp - dtr(MCl_n salt, W->S)/RT - n ln(x_Cl / M_w); total = alpha * free.
    The salt transfer is electroneutral (anchor + n Cl-), so no single-ion convention enters.
    """
    ln_free = (
        log_ksp * LN10
        - salt_transfer_kj / rt(temperature_k)
        - n_cl * math.log(x_cl / molar_mass_water)
    )
    return alpha * math.exp(ln_free)
