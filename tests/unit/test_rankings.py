"""Solvent rankings and their robustness across species forms (spec 13.2)."""

import pytest

from pcb_leaching.thermodynamics.rankings import (
    SALT_TRANSFER,
    SPECIES_TRANSFER,
    RankingPolicy,
    analyse,
    forms_from_rows,
)


def _rows(metal, forms: dict[str, dict[str, float]], temp=353.15, level="BP_TZVP"):
    return [
        {
            "descriptor": SPECIES_TRANSFER,
            "level": level,
            "temperature_k": temp,
            "metal": metal,
            "form_id": f,
            "form_charge": 0,
            "medium_id": m,
            "medium_status": "reported",
            "value_kj_mol": v,
            "scope": "production",
        }
        for f, media in forms.items()
        for m, v in media.items()
    ]


MEDIA = ["m1", "m2", "m3", "m4", "m5"]


def test_identical_order_is_robust():
    rows = _rows(
        "Cu",
        {
            "a": dict(zip(MEDIA, [-5, -3, -1, 0, 2], strict=True)),
            "b": dict(zip(MEDIA, [-50, -30, -10, 0, 20], strict=True)),  # scale does not matter
        },
    )
    rankings, pairs, verdicts = analyse(rows)
    (p,) = pairs
    assert p["spearman_rho"] == pytest.approx(1.0)
    assert p["kendall_tau_b"] == pytest.approx(1.0)
    assert p["top_k_jaccard"] == 1.0 and p["max_rank_shift"] == 0.0
    assert not p["small_sample"]
    (v,) = verdicts
    assert v["verdict"] == "robust" and v["same_best_medium"] is True
    assert [r["medium_id"] for r in rankings if r["form_id"] == "a"] == MEDIA
    assert rankings[0]["rank"] == 1.0


def test_reversed_order_is_not_robust():
    rows = _rows(
        "Ni",
        {
            "a": dict(zip(MEDIA, [1, 2, 3, 4, 5], strict=True)),
            "b": dict(zip(MEDIA, [5, 4, 3, 2, 1], strict=True)),
        },
    )
    _, pairs, verdicts = analyse(rows)
    assert pairs[0]["spearman_rho"] == pytest.approx(-1.0)
    assert pairs[0]["max_rank_shift"] == 4.0
    assert verdicts[0]["verdict"] == "not robust"
    assert verdicts[0]["same_best_medium"] is False


def test_ties_within_resolution_are_ties():
    rows = _rows("Fe", {"a": {"m1": 1.000, "m2": 1.004, "m3": 3.0}})
    rankings, _, _ = analyse(rows, RankingPolicy(tie_resolution_kj_mol=0.01))
    ranks = {r["medium_id"]: r["rank"] for r in rankings}
    assert ranks["m1"] == ranks["m2"] == 1.5 and ranks["m3"] == 3.0


def test_only_common_media_compared_and_small_samples_flagged():
    rows = _rows(
        "Pb",
        {
            "a": {"m1": 1.0, "m2": 2.0, "m3": 3.0, "m4": 4.0},
            "b": {"m1": 1.0, "m2": 2.0, "m3": 3.0},
        },
    )
    _, pairs, verdicts = analyse(rows)
    assert pairs[0]["n_common"] == 3 and pairs[0]["small_sample"]
    assert verdicts[0]["verdict"] == "robust" and verdicts[0]["small_sample"]
    rows = _rows("Pb", {"a": {"m1": 1.0, "m2": 2.0}, "b": {"m1": 2.0, "m2": 1.0}})
    _, pairs, verdicts = analyse(rows)
    assert pairs[0]["spearman_rho"] is None  # fewer than min_media
    assert verdicts[0]["verdict"] == "insufficient"


def test_single_form_and_temperatures_are_separate():
    rows = _rows("Al", {"a": {"m1": 1.0, "m2": 2.0, "m3": 0.0}}) + _rows(
        "Al", {"b": {"x1": 1.0, "x2": 2.0, "x3": 0.0}}, temp=333.15
    )
    _, pairs, verdicts = analyse(rows)
    assert not pairs
    assert {v["temperature_k"] for v in verdicts} == {333.15, 353.15}
    assert all(v["verdict"] == "insufficient" for v in verdicts)


def test_forms_from_rows_uses_library_metal_and_skips_solvent(lib):
    transfer = [
        {
            "species_id": "cu2_4_cl",
            "level": "BP_TZVP",
            "temperature_k": "353.15",
            "medium_id": "s02_mal.A_dry",
            "medium_status": "reported",
            "delta_tr_mu_kj_mol": "-3.5",
            "scope": "diagnostic",
        },
        {
            "species_id": "cl",
            "level": "BP_TZVP",
            "temperature_k": "353.15",
            "medium_id": "s02_mal.A_dry",
            "delta_tr_mu_kj_mol": "29.6",
        },
        {
            "species_id": "cu2",
            "level": "BP_TZVP",
            "temperature_k": "353.15",
            "medium_id": "s02_mal.A_dry",
            "delta_tr_mu_kj_mol": "",
        },
    ]
    salt = [
        {
            "salt_id": "salt_cu2_4_cl",
            "level": "BP_TZVP",
            "temperature_k": "353.15",
            "medium_id": "s02_mal.A_dry",
            "medium_status": "reported",
            "delta_tr_mu_salt_kj_mol": "-6.0",
            "scope": "diagnostic",
        },
    ]
    rows = forms_from_rows(transfer, salt, lib)
    assert [(r["descriptor"], r["metal"], r["form_id"]) for r in rows] == [
        (SPECIES_TRANSFER, "Cu", "cu2_4_cl"),
        (SALT_TRANSFER, "Cu", "salt_cu2_4_cl"),
    ]
    assert rows[0]["form_charge"] == -2 and rows[1]["form_charge"] == 0
