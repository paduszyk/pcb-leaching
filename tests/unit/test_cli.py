import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from pcb_leaching.cli import cli

REPO = Path(__file__).resolve().parents[2]


@pytest.fixture
def runner():
    return CliRunner()


def test_help_and_version(runner):
    assert runner.invoke(cli, ["--help"]).exit_code == 0
    res = runner.invoke(cli, ["--version"])
    assert res.exit_code == 0 and "pcb-leaching" in res.output


def test_library_validate(runner):
    res = runner.invoke(cli, ["library", "validate", "--json"])
    assert res.exit_code == 0, res.output
    summary = json.loads(res.output)["summary"]
    assert (summary["species"], summary["salts"], summary["reactions"], summary["errors"]) == (
        126,
        107,
        173,
        0,
    )


def test_library_collections_and_inspect(runner):
    res = runner.invoke(cli, ["library", "collections", "--json"])
    rows = {r["collection"]: r["species"] for r in json.loads(res.output)}
    assert rows["metal_peroxide_complexes"] == 0 and rows["bare_metal_ions"] == 11
    res = runner.invoke(cli, ["library", "inspect", "cu2_4_cl", "--json"])
    data = json.loads(res.output)
    assert data["charge"] == -2 and data["derived"]["salts"] == ["salt_cu2_4_cl"]
    bad = runner.invoke(cli, ["library", "inspect", "cu3"])
    assert bad.exit_code == 1 and "Unknown species" in bad.output


def test_compositions_validate(runner):
    res = runner.invoke(cli, ["compositions", "validate", "--json"])
    assert res.exit_code == 0
    statuses = {(r["formulation_id"], r["basis"]): r["status"] for r in json.loads(res.output)}
    assert statuses[("s03_mal_gly_naoh", "total_mass_100g")] == "blocked"
    assert statuses[("s02_mal", "total_mass_100g")] == "confirmed"
    res = runner.invoke(
        cli,
        [
            "compositions",
            "validate",
            "--formulation",
            "s03_mal_gly_naoh",
            "--scenario",
            "s03_mal_gly_naoh=neutralization_zwitterion",
        ],
    )
    assert res.exit_code == 0 and "x(hmal" in res.output
    assert runner.invoke(cli, ["compositions", "validate", "--scenario", "bad"]).exit_code == 2


def test_doctor_json_and_strict(runner, tmp_path):
    out = tmp_path / "diag" / "doctor.json"
    args = [
        "--project-root",
        str(tmp_path),
        "doctor",
        "--turbodir",
        str(tmp_path / "none"),
        "--json",
        "--output",
        str(out),
    ]
    res = runner.invoke(cli, args, env={"PCB_LEACHING_CONFIG": ""})
    assert res.exit_code == 0, res.output
    assert json.loads(out.read_text())["gate"]["turbomole"] == "blocked"
    assert runner.invoke(cli, [*args, "--strict"]).exit_code == 1


def test_config_show(runner):
    res = runner.invoke(
        cli,
        [
            "--project-root",
            str(REPO),
            "--config",
            str(REPO / "config.example.yaml"),
            "config",
            "show",
            "pilot",
        ],
    )
    assert res.exit_code == 0, res.output
    assert json.loads(res.output)["run"]["name"] == "pilot"
    assert (
        runner.invoke(cli, ["--project-root", str(REPO), "config", "show", "missing-run"]).exit_code
        == 1
    )
