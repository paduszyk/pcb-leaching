import pytest

from pcb_leaching.chemistry import molar_mass, parse_formula
from pcb_leaching.compositions.resolver import DRY_BASIS
from pcb_leaching.errors import CompositionError

# Spec Section 6.2 numerical fixtures (rounded molar masses there; few-ppm deviations expected).
FIXTURES = {
    ("s01_oxa", None): {
        "ch": 0.082175,
        "cl": 0.082175,
        "oxa": 0.082175,
        "wat": 0.735869,
        "h2o2": 0.017607,
    },
    ("s02_mal", None): {
        "ch": 0.081679,
        "cl": 0.081679,
        "mal": 0.081679,
        "wat": 0.728330,
        "h2o2": 0.026634,
    },
    ("s03_mal_gly_naoh", "neutralization_zwitterion"): {
        "ch": 0.059788,
        "cl": 0.059788,
        "mal": 0.037090,
        "hmal": 0.022698,
        "wat": 0.750029,
        "h2o2": 0.023846,
        "glyzw": 0.024063,
        "na": 0.022698,
    },
    ("s04_for", None): {
        "ch": 0.074331,
        "cl": 0.074331,
        "for": 0.148662,
        "wat": 0.681264,
        "h2o2": 0.021412,
    },
}


def M(f):
    return molar_mass(parse_formula(f))


@pytest.mark.parametrize(("key", "expected"), list(FIXTURES.items()), ids=lambda v: str(v))
def test_spec_mole_fraction_fixtures(resolver, key, expected):
    res = resolver.resolve(key[0], scenario=key[1])
    # Confirmed mass basis (2026-12-04); an S03 acid/base scenario stays a hypothesis.
    assert res.status == ("provisional" if key[1] else "confirmed")
    old = resolver.resolve(key[0], scenario=key[1], basis="provisional_total_mass_100g")
    assert old.status == "provisional" and old.mole_fractions == res.mole_fractions
    assert set(res.mole_fractions) == set(expected)
    for sid, x in expected.items():
        assert res.mole_fractions[sid] == pytest.approx(x, abs=1e-5), sid
    assert sum(res.mole_fractions.values()) == pytest.approx(1.0, abs=1e-14)
    assert res.total_mass_g == pytest.approx(100.0, abs=1e-9)
    assert res.net_charge_mol == pytest.approx(0.0, abs=1e-12)


def test_exact_formula_oracle_s02(resolver):
    """Exact Section 6.2 formulas; peroxide carrier water is not added."""
    r = 58.66 / (M("C5H14NOCl") + M("C3H4O4"))
    res = resolver.resolve("s02_mal")
    a = res.amounts_mol
    assert a["ch"] == pytest.approx(r, rel=1e-12) and a["mal"] == pytest.approx(r, rel=1e-12)
    assert a["wat"] == pytest.approx(38.67 / M("H2O"), rel=1e-12)
    assert a["h2o2"] == pytest.approx(2.67 / M("H2O2"), rel=1e-12)


def test_s01_hydrate_split_and_discrepancy(resolver):
    res = resolver.resolve("s01_oxa")
    r = 66.71 / (M("C5H14NOCl") + M("C2H2O4") + 2 * M("H2O"))
    assert res.amounts_mol["wat"] == pytest.approx(31.46 / M("H2O") + 2 * r, rel=1e-12)
    assert res.implied_total_water_wt_percent == pytest.approx(40.51, abs=0.005)
    assert len(res.warnings) == 1 and "40.58" in res.warnings[0]


def test_s03_blocked_without_scenario(resolver):
    res = resolver.resolve("s03_mal_gly_naoh")
    assert res.status == "blocked" and res.mole_fractions == {}
    assert "neutralization_zwitterion" in res.blocked_reason


def test_s03_formal_reagents_blocked_but_balanced(resolver):
    res = resolver.resolve("s03_mal_gly_naoh", scenario="formal_reagents")
    assert res.status == "blocked"
    assert res.amounts_mol["oh"] == pytest.approx(2.91 / M("NaOH"))
    assert res.total_mass_g == pytest.approx(100.0)


def test_s03_neutralization_bookkeeping(resolver):
    formal = resolver.resolve("s03_mal_gly_naoh", scenario="formal_reagents").amounts_mol
    neut = resolver.resolve(
        "s03_mal_gly_naoh", scenario="neutralization_neutral_glycine"
    ).amounts_mol
    b = 2.91 / M("NaOH")
    assert "oh" not in neut and "glyzw" not in neut and "gly" in neut
    assert neut["hmal"] == pytest.approx(b)
    assert neut["mal"] == pytest.approx(formal["mal"] - b)
    assert neut["wat"] == pytest.approx(formal["wat"] + b)
    assert neut["na"] == pytest.approx(b)


def test_dry_counterfactuals(resolver):
    assert resolver.resolve("s04_for", basis=DRY_BASIS).mole_fractions == pytest.approx(
        {"ch": 0.25, "cl": 0.25, "for": 0.5}
    )
    dry_s01 = resolver.resolve("s01_oxa", basis=DRY_BASIS)
    assert dry_s01.mole_fractions == pytest.approx({"ch": 1 / 3, "cl": 1 / 3, "oxa": 1 / 3})
    assert resolver.resolve("s03_mal_gly_naoh", basis=DRY_BASIS).status == "blocked"


def test_temperatures(resolver):
    assert resolver.resolve("s04_for").temperature_k == 333.15
    assert resolver.resolve("s02_mal").temperature_k == 353.15


@pytest.mark.parametrize(
    ("fid", "kwargs"),
    [
        ("s99", {}),
        ("s03_mal_gly_naoh", {"scenario": "nope"}),
        ("s02_mal", {"scenario": "x"}),
        ("s02_mal", {"basis": "unknown"}),
    ],
)
def test_invalid_requests(resolver, fid, kwargs):
    with pytest.raises(CompositionError):
        resolver.resolve(fid, **kwargs)
