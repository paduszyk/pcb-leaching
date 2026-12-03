import pytest

from pcb_leaching.chemistry import (
    add_counts,
    electron_count,
    hill_formula,
    molar_mass,
    multiplicity_parity_ok,
    parse_counts,
    parse_formula,
)
from pcb_leaching.errors import DefinitionError


def test_parse_formula():
    assert parse_formula("C5H14NO") == {"C": 5, "H": 14, "N": 1, "O": 1}
    assert parse_formula("Cl") == {"Cl": 1}


@pytest.mark.parametrize("bad", ["", "c5", "C(H2O)2", "H2O "])
def test_parse_formula_rejects(bad):
    with pytest.raises(DefinitionError):
        parse_formula(bad)


def test_parse_counts():
    assert parse_counts("cl:1;wat:3") == {"cl": 1, "wat": 3}
    assert parse_counts("") == {}
    for bad in ("cl", "cl:x", "cl:1;cl:2"):
        with pytest.raises(DefinitionError):
            parse_counts(bad)


def test_hill_and_add():
    assert hill_formula({"Cu": 1, "Cl": 2, "H": 8, "O": 4}) == "Cl2CuH8O4"
    assert hill_formula({"O": 4, "C": 3, "H": 2}) == "C3H2O4"
    assert add_counts(({"H": 2, "O": 1}, 2), ({"H": 2, "O": 1}, -2)) == {}


@pytest.mark.parametrize(
    ("formula", "expected"),  # spec Section 6.2 rounded molar masses
    [
        ("C5H14NOCl", 139.62),
        ("C2H2O4", 90.03),
        ("H2O", 18.015),
        ("C2H6O6", 126.07),
        ("C3H4O4", 104.06),
        ("CH2O2", 46.025),
        ("C2H5NO2", 75.067),
        ("NaOH", 39.997),
        ("H2O2", 34.015),
    ],
)
def test_molar_masses_match_spec(formula, expected):
    # Spec rounds oxalic acid dihydrate to 126.07; CIAAW 2021 gives 126.064 (= 90.034 + 2*18.015).
    # Recorded in docs/development-notes.md; full-precision values are used everywhere.
    tol = 0.01 if formula == "C2H6O6" else 0.006
    assert molar_mass(parse_formula(formula)) == pytest.approx(expected, abs=tol)


def test_electron_parity():
    assert electron_count({"Cu": 1}, 2) == 27
    assert multiplicity_parity_ok(27, 2)
    assert not multiplicity_parity_ok(27, 1)
    assert (
        multiplicity_parity_ok(24, 5)
        and multiplicity_parity_ok(24, 3)
        and multiplicity_parity_ok(24, 1)
    )
    assert not multiplicity_parity_ok(0, 3)
