import math

import pytest

from pcb_leaching.compositions.variants import VARIANTS, matched_variants, water_reference


def _per_ch(m):
    return {s: x / m.mole_fractions["ch"] for s, x in m.mole_fractions.items()}


@pytest.mark.parametrize("fid", ["s01_oxa", "s02_mal", "s04_for"])
def test_abc_share_dry_basis_and_water(resolver, fid):
    v = matched_variants(resolver, fid)
    assert tuple(v) == VARIANTS
    a, b, c = (_per_ch(v[k]) for k in VARIANTS)
    for m in v.values():
        assert m.usable
        assert math.isclose(sum(m.mole_fractions.values()), 1.0, rel_tol=1e-12)
        assert m.temperature_k == resolver.catalog.formulations[fid].reported.temperature_k
    # A: dry, no water or peroxide; B: same acid per ChCl, water but no peroxide; C: both.
    assert "wat" not in a and "h2o2" not in a
    assert "h2o2" not in b and b["wat"] > 0
    assert math.isclose(b["wat"], c["wat"], rel_tol=1e-12)
    assert c["h2o2"] > 0
    for acid in set(a) - {"ch", "cl"}:
        assert math.isclose(a[acid], b[acid], rel_tol=1e-12)
        assert math.isclose(b[acid], c[acid], rel_tol=1e-12)


def test_s01_dry_excludes_crystal_water_but_b_includes_it(resolver):
    v = matched_variants(resolver, "s01_oxa")
    b = _per_ch(v["B_water"])
    wet = resolver.resolve("s01_oxa")
    assert math.isclose(b["wat"], wet.amounts_mol["wat"] / wet.amounts_mol["ch"], rel_tol=1e-12)
    assert b["wat"] > 2.0  # two hydrate waters per ChCl plus added water
    assert "wat" not in v["A_dry"].mole_fractions


def test_c_equals_resolved_wet_formulation(resolver):
    v = matched_variants(resolver, "s02_mal")
    wet = resolver.resolve("s02_mal")
    for s, x in wet.mole_fractions.items():
        assert math.isclose(v["C_water_h2o2"].mole_fractions[s], x, rel_tol=1e-12)
    assert v["C_water_h2o2"].status == "provisional"


def test_s03_without_scenario_is_blocked_and_has_no_dry_counterpart(resolver):
    v = matched_variants(resolver, "s03_mal_gly_naoh")
    assert all(not m.usable for m in v.values())
    v = matched_variants(resolver, "s03_mal_gly_naoh", scenario="neutralization_zwitterion")
    assert not v["A_dry"].usable
    assert v["B_water"].usable and v["C_water_h2o2"].usable
    assert "oh" not in v["B_water"].mole_fractions
    assert v["B_water"].scenario == "neutralization_zwitterion"


def test_water_reference():
    m = water_reference(353.15)
    assert m.mole_fractions == {"wat": 1.0}
    assert m.kind == "reference" and m.usable
