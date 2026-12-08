"""Milestone 6: leaching-margin thermodynamics and the redox reference data."""

import math
from importlib.resources import files

import pytest
import yaml

from pcb_leaching.thermodynamics import oxidative as ox

T = 353.15
RT = ox.rt(T)
F = ox.F_KJ_PER_V


def test_value_at_exact_and_fallback():
    table = {298.15: 1.0, 353.15: 2.0}
    assert ox.value_at(table, 353.15) == (2.0, True)
    assert ox.value_at(table, 333.15) == (1.0, False)
    assert ox.value_at({298.15: 1.0}, 298.15) == (1.0, True)
    with pytest.raises(KeyError):
        ox.value_at({}, T)
    with pytest.raises(KeyError):
        ox.value_at({333.15: 1.0}, T)


def test_van_t_hoff_agcl():
    assert ox.van_t_hoff(-9.748, None, T) == -9.748
    # Endothermic dissolution: more soluble when hot (Ksp_sinks sheet, dH 65.72 kJ/mol).
    assert ox.van_t_hoff(-9.748, 65.72, T) == pytest.approx(-7.956, abs=0.005)


def test_activity_from_mu_scales():
    # Same pseudo potential, pure-liquid reference: a = x.
    assert ox.activity_from_mu(5.0, 0.7, 5.0, T, molal_reference=False) == pytest.approx(0.7)
    # Molal reference: x = M_w corresponds to 1 mol/kg.
    assert ox.activity_from_mu(5.0, 0.018015, 5.0, T, molal_reference=True) == pytest.approx(1.0)
    # A pseudo potential higher by RT ln 2 doubles the activity.
    a = ox.activity_from_mu(5.0 + RT * math.log(2), 0.5, 5.0, T, molal_reference=False)
    assert a == pytest.approx(1.0)
    with pytest.raises(ValueError):
        ox.activity_from_mu(0.0, 0.0, 0.0, T, molal_reference=False)


def test_oxidant_potential_nernst():
    assert ox.oxidant_potential(1.7251, T, 1.0, 0.0, 1.0) == pytest.approx(1.7251)
    slope = RT * math.log(10) / F
    e1 = ox.oxidant_potential(1.7251, T, 1.0, 1.0, 1.0)
    assert 1.7251 - e1 == pytest.approx(slope)
    assert slope == pytest.approx(0.0701, abs=1e-4)
    # Lower water activity raises E (water is a product).
    assert ox.oxidant_potential(1.7, T, 1.0, 2.0, 0.5) > ox.oxidant_potential(1.7, T, 1.0, 2.0, 1.0)


def test_exchange_gibbs_and_alpha():
    g = ox.exchange_gibbs(0.0, 0.0, 2, T)
    assert g == pytest.approx(2 * RT * math.log(0.018015))
    g = ox.exchange_gibbs(1.0, 0.0, 0, T)
    assert g == pytest.approx(-RT * math.log(10))
    assert ox.side_reaction_coefficient([], T) == 1.0
    assert ox.side_reaction_coefficient([g], T) == pytest.approx(11.0)


def test_formal_potential():
    assert ox.formal_potential(0.34, 0.0, 1.0, 2, T) == pytest.approx(0.34)
    # A medium that stabilises the anchor by zF * 0.1 V lowers E' by 0.1 V.
    assert ox.formal_potential(0.34, -2 * F * 0.1, 1.0, 2, T) == pytest.approx(0.24)
    # Complexation by a factor 10 lowers E' by (RT ln 10)/(zF).
    e = ox.formal_potential(0.34, 0.0, 10.0, 2, T)
    assert 0.34 - e == pytest.approx(RT * math.log(10) / (2 * F))


def test_van_t_hoff_cp_oxalic_acid():
    # Kettler et al. 1998: pK1 1.401, dH -0.7 kJ/mol, dCp -231 J/(K mol).
    lk = ox.van_t_hoff_cp(-1.401, -0.7, -231.0, T)
    assert -lk == pytest.approx(1.584, abs=0.002)
    assert ox.van_t_hoff_cp(-1.401, -0.7, -231.0, 298.15) == pytest.approx(-1.401)
    # dCp = 0 reduces to van 't Hoff.
    assert ox.van_t_hoff_cp(-4.0, 10.0, 0.0, T) == pytest.approx(ox.van_t_hoff(-4.0, 10.0, T))


def test_debye_huckel():
    assert ox.debye_huckel_a(298.15) == pytest.approx(0.5092, abs=0.002)
    assert ox.debye_huckel_a(353.15) > ox.debye_huckel_a(333.15) > ox.debye_huckel_a(298.15)
    with pytest.raises(KeyError):
        ox.debye_huckel_a(310.0)
    assert ox.log_gamma_dh(0, 4.0, 0.5, 1.0) == 0.0
    assert ox.log_gamma_dh(1, 4.0, 0.5, 1.0) == pytest.approx(-0.5 * 2 / 3)
    assert ox.log_gamma_dh(2, 4.0, 0.5, 1.0) == pytest.approx(4 * ox.log_gamma_dh(1, 4.0, 0.5, 1.0))


def test_free_oxalate_activity():
    a, f0 = ox.free_oxalate_activity(1.0, 1.0, 4.0, 1.0)
    # h = K1: half neutral, half HOx- (C2O4 2- negligible).
    assert f0 == pytest.approx(1 / (2 + 1e-3))
    assert a == pytest.approx(f0 * 1e-3)


def test_oxalate_sink_solubility():
    # Water-like: m = Ksp / a_ox for a 1:1 salt.
    assert ox.oxalate_sink_solubility_molal(-9.0, 1, 0.0, 1e-3, 1.0, T) == pytest.approx(1e-6)
    # 2:1 salt: m = sqrt(Ksp / a_ox).
    assert ox.oxalate_sink_solubility_molal(-11.0, 2, 0.0, 1e-3, 1.0, T) == pytest.approx(1e-4)
    # Anchor stabilised by RT ln 10: ten times more soluble (1:1).
    s = ox.oxalate_sink_solubility_molal(-9.0, 1, -RT * math.log(10), 1e-3, 1.0, T)
    assert s == pytest.approx(1e-5)


def test_sink_solubility():
    # Water-like medium (no transfer), 1 mol/kg chloride, no complexation: m = Ksp.
    assert ox.sink_solubility_molal(-9.0, 0.0, 1, 0.018015, 1.0, T) == pytest.approx(1e-9)
    # A medium that destabilises the salt by RT ln 10 raises solubility tenfold;
    # complexation multiplies the total.
    s = ox.sink_solubility_molal(-9.0, -RT * math.log(10), 1, 0.018015, 5.0, T)
    assert s == pytest.approx(5e-8)


@pytest.fixture(scope="module")
def reference():
    path = files("pcb_leaching.definitions") / "redox_reference.yaml"
    return yaml.safe_load(path.read_text())


def test_reference_structure(reference):
    assert set(reference["oxidant"]["e0_v"]) >= {298.15, 333.15, 353.15}
    for state, m in reference["metals"].items():
        assert m["anchor"].startswith(state + "_"), state
        assert 298.15 in m["e0_v"], state
        for n, entry in m["chloro"].items():
            assert entry["species"], (state, n)
            for sp in entry["species"]:
                assert sp.startswith(f"{state}_{n}_cl"), (state, n, sp)
            if entry["log_beta"] is not None:
                assert 298.15 in entry["log_beta"], (state, n)
    for sink in reference["chloride_sinks"].values():
        assert sink["metal"] in reference["metals"]
    for sink in reference["oxalate_sinks"].values():
        assert sink["metal"] in reference["metals"]
        assert sink["n_metal"] * reference["metals"][sink["metal"]]["z"] == 2
    for state in reference["oxalato_complexes"]:
        assert state in reference["metals"]
    assert set(reference["molar_masses_g_mol"]) == {
        reference["metals"][s]["element"] for s in reference["metals"]
    }


def test_reference_species_exist(reference):
    from pcb_leaching.library.loader import load_library

    lib = load_library()
    ids = set(lib.species) if hasattr(lib, "species") else set()
    if not ids:
        pytest.skip("library exposes no species mapping")
    for m in reference["metals"].values():
        assert m["anchor"] in ids
        for entry in m["chloro"].values():
            for sp in entry["species"]:
                assert sp in ids, sp
    for state, entries in reference["oxalato_complexes"].items():
        anchor = lib.species[reference["metals"][state]["anchor"]]
        for k, e in entries.items():
            sp = lib.species[e["species"]]
            assert sp.ligands.get("ox") == int(k), e["species"]
            # hexaaqua anchor + k ox -> complex + released waters (water balance)
            assert anchor.ligands["wat"] - sp.ligands.get("wat", 0) == e["water_released"]
