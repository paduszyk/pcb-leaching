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


# Water density (g/cm3) at the project temperatures, for the Debye-Hueckel A parameter.
_WATER_DENSITY = {298.15: 0.99705, 333.15: 0.98320, 353.15: 0.97179}


def debye_huckel_a(temperature_k: float) -> float:
    """Debye-Hueckel A (kg^1/2 mol^-1/2, log10 basis) of water at T.

    A = 1.82483e6 sqrt(rho) / (eps T)^(3/2); eps from Malmberg & Maryott (1956).
    Water, not the medium, is used: the media are about 75 mol% water, and a lower medium
    permittivity would make the correction larger.
    """
    rho = _WATER_DENSITY.get(round(temperature_k, 2))
    if rho is None:
        raise KeyError(f"no water density tabulated at {temperature_k} K")
    t = temperature_k - 273.15
    eps = 87.740 - 0.40008 * t + 9.398e-4 * t**2 - 1.410e-6 * t**3
    return 1.82483e6 * math.sqrt(rho) / (eps * temperature_k) ** 1.5


def log_gamma_dh(charge: int, ionic_strength: float, a_param: float, ba: float) -> float:
    """Extended Debye-Hueckel log10 gamma = -A z^2 sqrt(I) / (1 + Ba sqrt(I)).

    Long-range electrostatics only, which COSMO-RS does not contain. A sensitivity test at
    the media's ionic strengths (about 4-6 mol/kg), far outside the law's validity range.
    """
    sq = math.sqrt(ionic_strength)
    return -a_param * charge**2 * sq / (1.0 + ba * sq)


def van_t_hoff_cp(
    log_k_298: float, dh_kj_mol: float, dcp_j_mol_k: float, temperature_k: float
) -> float:
    """log10 K at T with constant reaction heat capacity."""
    t0 = 298.15
    dcp = dcp_j_mol_k / 1000.0
    ln_k = (
        log_k_298 * LN10
        - dh_kj_mol / R_KJ * (1.0 / temperature_k - 1.0 / t0)
        + dcp / R_KJ * (t0 / temperature_k - 1.0 + math.log(temperature_k / t0))
    )
    return ln_k / LN10


def free_oxalate_activity(a_h2ox: float, pk1: float, pk2: float, ph: float) -> tuple[float, float]:
    """(a_ox2-, neutral fraction) from neutral oxalic acid activity and pH (aqueous constants).

    a_h2ox is the activity of all oxalic acid treated as neutral (as COSMO-RS models it); the
    neutral fraction f0 = 1 / (1 + K1/h + K1 K2/h^2) corrects it to the H2ox form.
    """
    h = 10.0**-ph
    k1, k2 = 10.0**-pk1, 10.0**-pk2
    f0 = 1.0 / (1.0 + k1 / h + k1 * k2 / h**2)
    return a_h2ox * f0 * k1 * k2 / h**2, f0


def oxalate_sink_solubility_molal(
    log_ksp: float,
    n_metal: int,
    transfer_anchor_kj: float,
    a_ox: float,
    alpha: float,
    temperature_k: float,
) -> float:
    """Total dissolved metal (mol per kg-water-equivalent) in equilibrium with M_n(C2O4)(s).

    ln m_free = [ln Ksp - n dtr(anchor)/RT - ln a_ox] / n; total = alpha * m_free, where alpha
    includes chloro and oxalato complexes. Single-ion anchor transfer with a pH-derived oxalate
    activity: the same mixed convention as the margin.
    """
    ln_free = (
        log_ksp * LN10 - n_metal * transfer_anchor_kj / rt(temperature_k) - math.log(a_ox)
    ) / n_metal
    return alpha * math.exp(ln_free)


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
