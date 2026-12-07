"""Literature metal radii and the metal-radius sensitivity protocols (no licensed software)."""

from __future__ import annotations

import pytest

from pcb_leaching.errors import DefinitionError
from pcb_leaching.turbomole.protocols import load_registry
from pcb_leaching.turbomole.radii import load_metal_radii, parse_radii


def test_reconstruction_reproduces_kalvoda_table_s2():
    m = load_metal_radii()
    checks = [(c.shannon_cr_a, c.kalvoda_table_s2_a) for c in m.data.reconstruction_check]
    checks += [(i.shannon_cr_a, i.kalvoda_table_s2_a) for i in m.data.ions if i.kalvoda_table_s2_a]
    assert len(checks) == 9  # every ion of Kalvoda et al. Table S2
    for cr, expected in checks:
        assert m.from_cr(cr) == pytest.approx(expected, abs=1e-9)


@pytest.mark.parametrize(
    ("set_name", "element", "ox", "radius"),
    [
        ("kalvoda", "Cu", 2, 1.98),
        ("kalvoda", "Fe", 3, 1.78),
        ("kalvoda", "Au", 1, 3.43),
        ("kalvoda", "Sn", 2, 2.55),  # no Shannon radius: vendor value kept
        ("kalvoda_m10", "Cu", 2, 1.78),
        ("kalvoda_m10", "Pb", 2, 2.72),
        ("kalvoda_m10", "Sn", 2, 2.295),
    ],
)
def test_radius_lookup(set_name, element, ox, radius):
    assert load_metal_radii().radius(set_name, element, ox) == pytest.approx(radius, abs=1e-9)


def test_every_project_metal_ion_has_a_radius(lib):
    m = load_metal_radii()
    ions = {(sp.metal, sp.oxidation_state) for sp in lib.species.values() if sp.metal}
    missing = sorted(i for i in ions if m.ion(*i) is None)
    assert not missing


def test_unknown_ion_or_set_is_refused():
    m = load_metal_radii()
    with pytest.raises(DefinitionError, match="no kalvoda radius"):
        m.radius("kalvoda", "Zn", 2)
    with pytest.raises(DefinitionError, match="unknown metal radius set"):
        m.radius("nope", "Cu", 2)


def test_radius_file_validation():
    base = b"""schema: 1
checked_against_clean_copy: false
sources: {}
scaling: {reference_ion: Zn2+, reference_cr_a: 0.88, reference_radius_a: 2.0}
sets: {kalvoda: {scale: 1.0, description: x}}
"""
    with pytest.raises(DefinitionError, match="exactly one"):
        parse_radii(base + b"ions: [{element: Cu, oxidation_state: 2}]\n")
    with pytest.raises(DefinitionError, match="duplicate"):
        parse_radii(
            base
            + b"ions: [{element: Cu, oxidation_state: 2, fixed_radius_a: 2.0},"
            + b" {element: Cu, oxidation_state: 2, fixed_radius_a: 2.1}]\n"
        )


def test_sensitivity_protocols_in_registry():
    reg = load_registry()
    base = reg.protocol("BP_TZVP").stages["tzvp_cosmo"]
    for level, rset, geo in (
        ("BP_TZVP_KR", "kalvoda", "BP_TZVP"),
        ("BP_TZVP_KR10", "kalvoda_m10", "BP_TZVP"),
        ("BP_TZVP_KR0", "vendor", "BP_TZVP"),
        ("BP_TZVP_MR0", "vendor", "BP_TZVP_MR"),
        ("BP_TZVP_MR10", "kalvoda_m10", "BP_TZVP_MR"),
        ("BP_TZVP_MRP10", "kalvoda_p10", "BP_TZVP_MR"),
    ):
        p = reg.protocol(level)
        assert p.status == "sensitivity" and p.opt_in and p.ctd == "BP_TZVP_26.ctd"
        (stage,) = reg.chain(level)
        st = stage.spec
        assert st.radius_set == rset and st.geometry_from_level == geo
        assert st.geometry == "single_point"
        # Every electronic-structure and cavity setting is the BP_TZVP one.
        for key in (
            "basis",
            "jbas",
            "ecp",
            "cosmo_variant",
            "use_contcav",
            "isorad",
            "weight_derivatives",
            "ricore",
            "scfiterlimit",
            "cosmo_out",
        ):
            assert getattr(st, key) == getattr(base, key), key


def test_unchecked_shannon_values_are_gated(monkeypatch):
    m = load_metal_radii()
    # Ions in Kalvoda Table S2 are independently confirmed; fixed radii need no check.
    assert m.unconfirmed_reason("Cu", 2) is None
    assert m.unconfirmed_reason("Sn", 2) is None
    unchecked = m.data.model_copy(update={"checked_against_clean_copy": False})
    assert "clean copy" in type(m)(unchecked, m.sha256).unconfirmed_reason("Fe", 3)
    checked = m.data.model_copy(update={"checked_against_clean_copy": True})
    assert type(m)(checked, m.sha256).unconfirmed_reason("Fe", 3) is None


def test_metal_exposure_of_a_bare_ion():
    from pathlib import Path

    from pcb_leaching.library.exposure import exposure_of

    f = Path(__file__).parents[1] / "fixtures/turbomole/tmolex_2026/svp/ag1/job_0001/job_0001.cosmo"
    total, m_area, q_pct, n, radius = exposure_of(f.read_text(), "Ag")
    assert total > 0 and m_area == pytest.approx(total) and q_pct == pytest.approx(100.0)
    assert n > 0 and radius is not None
    total, m_area, q_pct, n, _ = exposure_of(f.read_text(), "Cu")  # metal not present
    assert m_area == 0 and n == 0 and q_pct == 0


def test_p10_set_is_symmetric_to_m10():
    m = load_metal_radii()
    assert m.data.sets["kalvoda_p10"].scale == 1.1
    assert m.radius("kalvoda_p10", "Cu", 2) == 2.18  # 0.87 x 2.00/0.88 x 1.1
    assert m.radius("kalvoda_p10", "Sn", 2) == 2.805  # fixed 2.55 x 1.1


def test_production_metal_radius_protocol_in_registry():
    """BP_TZVP_MR: BP_TZVP optimization with the kalvoda metal radii (amended protocol)."""
    reg = load_registry()
    base = reg.protocol("BP_TZVP").stages["tzvp_cosmo"]
    p = reg.protocol("BP_TZVP_MR")
    assert p.status == "amended" and p.amendment_notes and p.ctd == "BP_TZVP_26.ctd"
    (stage,) = reg.chain("BP_TZVP_MR")
    st = stage.spec
    assert st.radius_set == "kalvoda" and st.geometry_from_level == "BP_TZVP"
    assert st.geometry == "optimize"
    for key in (
        "basis",
        "jbas",
        "ecp",
        "cosmo_variant",
        "use_contcav",
        "isorad",
        "weight_derivatives",
        "ricore",
        "scfiterlimit",
        "cosmo_out",
        "jobex_arguments",
    ):
        assert getattr(st, key) == getattr(base, key), key
