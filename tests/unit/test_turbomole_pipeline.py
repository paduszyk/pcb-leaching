"""End-to-end TURBOMOLE workflow against a fake TURBOMOLE (no licensed software).

The fake programs write outputs in the native layout; the values are synthetic. These tests
exercise planning, input preparation, the manifest, attempts, validation, dependency
handling, selection and publication. They do not validate any physics.
"""

from __future__ import annotations

import json
import sqlite3
import sys

import pytest
import yaml
from click.testing import CliRunner
from conftest import TMOLEX_FIXTURES, install_fake_turbomole, write_synthetic_evidence

from pcb_leaching.cli import cli

pytestmark = pytest.mark.skipif(
    sys.platform == "win32", reason="fake TURBOMOLE uses POSIX executable scripts"
)

RUN = "fake-pilot"


@pytest.fixture()
def project(tmp_path, monkeypatch):
    root = tmp_path / "proj"
    (root / "configs").mkdir(parents=True)
    (root / "pyproject.toml").write_text("[project]\nname='x'\n")
    tm = install_fake_turbomole(tmp_path / "TURBOMOLE")
    (root / "config.yaml").write_text(
        yaml.safe_dump({"software": {"turbomole": {"root": tm}}, "execution": {"workers": 2}})
    )
    (root / "configs" / f"{RUN}.yaml").write_text(
        yaml.safe_dump(
            {
                "name": RUN,
                "levels": ["BP_TZVP", "BP_TZVPD_FINE"],
                "species": {"ids": ["cu2", "ag1", "cu2_2_cl", "wat", "sn4"]},
            }
        )
    )
    monkeypatch.delenv("FAKE_TM_MODE", raising=False)
    return root


def invoke(project, *args, ok=True):
    res = CliRunner().invoke(cli, ["--project-root", str(project), *args], catch_exceptions=False)
    if ok:
        assert res.exit_code == 0, res.output
    return res


def setup_evidence(project):
    invoke(
        project,
        "library",
        "build",
        "--species",
        "cu2",
        "--species",
        "ag1",
        "--species",
        "cu2_2_cl",
        "--species",
        "wat",
        "--species",
        "sn4",
    )
    invoke(project, "turbomole", "harvest", str(TMOLEX_FIXTURES), "--name", "fixtures")
    write_synthetic_evidence(project / "library" / "turbomole" / "evidence", ("H", "O", "Cl"))


def manifest_rows(project):
    db = sqlite3.connect(project / "runs" / RUN / "manifest.sqlite")
    rows = {r[0]: (r[1], r[2]) for r in db.execute("SELECT job_id, status, reason FROM jobs")}
    db.close()
    return rows


def test_plan_without_evidence_blocks_everything(project):
    invoke(project, "library", "build", "--species", "cu2")
    res = invoke(project, "turbomole", "plan", RUN, "--species", "cu2", "--json")
    data = json.loads(res.output[res.output.index("{") :])
    assert data["jobs"] and all(j["status"] == "blocked" for j in data["jobs_detail"])
    res = invoke(project, "turbomole", "plan", RUN, "--species", "cu2", "--strict", ok=False)
    assert res.exit_code == 1


def test_full_workflow(project):
    setup_evidence(project)
    res = invoke(project, "turbomole", "plan", RUN, "--json")
    plan = json.loads(res.stdout)
    detail = {j["job_id"]: j for j in plan["jobs_detail"]}
    # Monatomic FINE jobs do not depend on a TZVP job; polyatomic ones do.
    assert detail["cu2__atom_m2__BP_TZVPD_FINE.fine_sp"]["depends_on"] == []
    assert detail["wat__seed1_m1__BP_TZVPD_FINE.fine_sp"]["depends_on"] == [
        "wat__seed1_m1__BP_TZVP.tzvp_cosmo"
    ]
    # The TZVP stage is shared between both levels.
    assert detail["wat__seed1_m1__BP_TZVP.tzvp_cosmo"]["levels"] == ["BP_TZVP", "BP_TZVPD_FINE"]
    # Sn has no def-TZVP evidence in the fixtures -> blocked, never approximated.
    sn = detail["sn4__atom_m1__BP_TZVP.tzvp_cosmo"]
    assert sn["status"] == "blocked" and "Sn def-TZVP" in sn["reason"]

    invoke(project, "turbomole", "prepare", RUN)
    jobdir = project / "runs" / RUN / "turbomole" / "jobs" / "wat__seed1_m1__BP_TZVP.tzvp_cosmo"
    assert (jobdir / "input" / "control").is_file() and (jobdir / "input" / "coord").is_file()
    fine_dir = jobdir.parent / "wat__seed1_m1__BP_TZVPD_FINE.fine_sp" / "input"
    assert not (fine_dir / "coord").exists()  # geometry comes from the validated TZVP job

    res = invoke(project, "turbomole", "run", RUN, "--dry-run")
    assert "nothing started" in res.output
    assert not list(project.glob("runs/*/turbomole/jobs/*/attempts"))

    invoke(project, "turbomole", "run", RUN, "--no-progress")
    rows = manifest_rows(project)
    assert rows["wat__seed1_m1__BP_TZVPD_FINE.fine_sp"][0] == "completed"
    assert rows["cu2_2_cl__lin_m2__BP_TZVP.tzvp_cosmo"][0] == "completed"
    assert rows["sn4__atom_m1__BP_TZVP.tzvp_cosmo"][0] == "blocked"
    fine_attempt = fine_dir.parent / "attempts" / "0001"
    tz_attempt = jobdir / "attempts" / "0001"
    assert (fine_attempt / "coord").read_text() == (tz_attempt / "coord").read_text()

    res = invoke(project, "turbomole", "collect", RUN, "--json")
    sel = {(s["species_id"], s["level"]): s for s in json.loads(res.stdout)}
    assert sel[("cu2_2_cl", "BP_TZVP")]["status"] == "published"
    assert len(sel[("cu2_2_cl", "BP_TZVP")]["alternatives"]) == 2  # bent and linear
    assert sel[("sn4", "BP_TZVP")]["status"] == "not_calculated"
    lib = project / "library" / "cosmo"
    man = json.loads((lib / "BP_TZVPD_FINE" / "manifest.json").read_text())
    e = man["entries"]["wat"]
    assert e["readiness"] == "unverified" and e["static_validation"] == "passed"
    assert (lib / "BP_TZVPD_FINE" / "wat.cosmo").read_bytes() == (
        fine_attempt / "out_fine.cosmo"
    ).read_bytes()
    assert e["protocol"]["target_ctd"] == "BP_TZVPD_FINE_26.ctd"
    res = invoke(project, "turbomole", "collect", RUN, "--json")
    assert {s["status"] for s in json.loads(res.stdout) if s["species_id"] == "wat"} == {
        "unchanged"
    }
    res = invoke(project, "library", "readiness", "--json")
    assert json.loads(res.stdout)["entries"]["BP_TZVP"]["cu2"]["readiness"] == "unverified"

    # A second run does nothing: completed jobs are reused by fingerprint.
    res = invoke(project, "turbomole", "run", RUN, "--no-progress")
    assert "nothing to run" in res.output

    # Evidence for an unused element changes no input: nothing becomes stale.
    ev = project / "library" / "turbomole" / "evidence"
    write_synthetic_evidence(ev, ("H", "O", "Cl", "C"), name="synthetic")
    res = invoke(project, "turbomole", "run", RUN, "--no-progress")
    assert "nothing to run" in res.output
    # A changed value that enters the inputs (the O radius) makes the prepared jobs stale.
    data = json.loads((ev / "synthetic" / "evidence.json").read_text())
    data["jobs"][0]["cosmo_radii"]["O"] = 1.80
    (ev / "synthetic" / "evidence.json").write_text(json.dumps(data))
    res = invoke(project, "turbomole", "run", RUN, "--no-progress", ok=False)
    assert "prepare" in res.output  # inputs differ from the plan: refuse to run stale inputs


def test_failures_are_categorized(project, monkeypatch):
    setup_evidence(project)
    invoke(project, "turbomole", "prepare", RUN, "--species", "wat", "--species", "cu2")
    monkeypatch.setenv("FAKE_TM_MODE", "proton_transfer")
    res = invoke(project, "turbomole", "run", RUN, "--species", "wat", "--no-progress", ok=False)
    assert res.exit_code == 1
    rows = manifest_rows(project)
    status, reason = rows["wat__seed1_m1__BP_TZVP.tzvp_cosmo"]
    assert status == "invalid_output" and reason.startswith("identity_changed")
    # The dependent FINE job never runs on an invalid geometry.
    assert rows["wat__seed1_m1__BP_TZVPD_FINE.fine_sp"][0] == "blocked"

    monkeypatch.setenv("FAKE_TM_MODE", "scf_fail")
    invoke(project, "turbomole", "run", RUN, "--species", "cu2", "--no-progress", ok=False)
    status, reason = manifest_rows(project)["cu2__atom_m2__BP_TZVP.tzvp_cosmo"]
    assert status == "failed" and "process_failed" in reason

    # Failed jobs are retried only on request, and --force never skips validation.
    monkeypatch.setenv("FAKE_TM_MODE", "ok")
    res = invoke(project, "turbomole", "run", RUN, "--species", "cu2", "--no-progress")
    assert "nothing to run" in res.output
    invoke(project, "turbomole", "run", RUN, "--species", "cu2", "--retry-failed", "--no-progress")
    assert manifest_rows(project)["cu2__atom_m2__BP_TZVP.tzvp_cosmo"][0] == "completed"
    attempts = sorted(
        p.name
        for p in (
            project
            / "runs"
            / RUN
            / "turbomole"
            / "jobs"
            / "cu2__atom_m2__BP_TZVP.tzvp_cosmo"
            / "attempts"
        ).iterdir()
    )
    assert attempts == ["0001", "0002"]  # the failed attempt is preserved

    monkeypatch.setenv("FAKE_TM_MODE", "wrong_occupation")
    invoke(project, "turbomole", "prepare", RUN, "--species", "wat")
    invoke(
        project,
        "turbomole",
        "run",
        RUN,
        "--species",
        "wat",
        "--retry-failed",
        "--force",
        "--max-attempts",
        "5",
        "--no-progress",
        ok=False,
    )
    status, reason = manifest_rows(project)["wat__seed1_m1__BP_TZVP.tzvp_cosmo"]
    assert status == "invalid_output" and reason.startswith("electronic_state_changed")


def test_geometry_not_converged_and_timeout(project, monkeypatch):
    setup_evidence(project)
    invoke(project, "turbomole", "prepare", RUN, "--species", "wat", "--level", "BP_TZVP")
    monkeypatch.setenv("FAKE_TM_MODE", "geo_fail")
    invoke(project, "turbomole", "run", RUN, "--species", "wat", "--no-progress", ok=False)
    status, reason = manifest_rows(project)["wat__seed1_m1__BP_TZVP.tzvp_cosmo"]
    assert status == "invalid_output" and reason.startswith("geometry_not_converged")

    monkeypatch.setenv("FAKE_TM_MODE", "sleep")
    invoke(project, "turbomole", "prepare", RUN, "--species", "ag1", "--level", "BP_TZVP")
    invoke(
        project,
        "turbomole",
        "run",
        RUN,
        "--species",
        "ag1",
        "--level",
        "BP_TZVP",
        "--timeout-minutes",
        "0.02",
        "--no-progress",
        ok=False,
    )
    status, reason = manifest_rows(project)["ag1__atom_m1__BP_TZVP.tzvp_cosmo"]
    assert status == "interrupted" and "process_interrupted" in reason


def test_contradictory_overrides_rejected(project):
    setup_evidence(project)
    res = invoke(project, "turbomole", "plan", RUN, "--species", "ni2", ok=False)
    assert res.exit_code == 1 and "outside the run configuration" in res.output
    res = invoke(project, "turbomole", "plan", RUN, "--level", "svp", ok=False)
    assert res.exit_code == 1 and "not enabled" in res.output


def test_svp_am1_is_blocked(project):
    setup_evidence(project)
    cfg = project / "configs" / f"{RUN}.yaml"
    data = yaml.safe_load(cfg.read_text())
    data["levels"] = ["BP_SVP_AM1"]
    cfg.write_text(yaml.safe_dump(data))
    res = invoke(project, "turbomole", "plan", RUN, "--json")
    plan = json.loads(res.stdout)
    assert plan["jobs"] == 0
    assert all("protocol blocked" in v for v in plan["blocked_species_levels"].values())


def test_sysname_fallbacks(tmp_path, monkeypatch):
    from pcb_leaching.turbomole.environment import EnvironmentError_, resolve_environment

    root = tmp_path / "TM"
    install_fake_turbomole(root)
    monkeypatch.delenv("TURBOMOLE_SYSNAME", raising=False)
    env = resolve_environment(root, sysname=None)
    assert (env.sysname, env.sysname_source) == ("fakearch", "sysname script")
    assert env.env["TURBOMOLE_SYSNAME"] == "fakearch"
    # A sysname script that fails (as on the reference Mac outside TmoleX).
    (root / "scripts" / "sysname").write_text("#!/bin/sh\necho 'unknown machine' >&2\nexit 1\n")
    env = resolve_environment(root, sysname=None)
    assert env.sysname == "fakearch" and "status 1" in env.sysname_source
    # A parallel build next to the serial one is ignored (reference Mac layout).
    (root / "bin" / "fakearch_smp").mkdir()
    (root / "bin" / "fakearch_smp" / "ridft").write_text("")
    assert resolve_environment(root, sysname=None).sysname == "fakearch"
    # Ambiguous: two serial binary directories -> explicit setting required.
    (root / "bin" / "other").mkdir()
    (root / "bin" / "other" / "ridft").write_text("")
    with pytest.raises(EnvironmentError_, match="Set software.turbomole.sysname"):
        resolve_environment(root, sysname=None)
    assert resolve_environment(root, sysname="fakearch").sysname_source == "configuration"
    monkeypatch.setenv("TURBOMOLE_SYSNAME", "fakearch")
    assert resolve_environment(root, sysname=None).sysname_source.startswith("environment")


def test_scf_rescue_applied_only_on_retry(project, monkeypatch):
    setup_evidence(project)
    invoke(project, "turbomole", "prepare", RUN, "--species", "cu2", "--level", "BP_TZVP")
    monkeypatch.setenv("FAKE_TM_MODE", "scf_fail_unless_rescued")
    jid = "cu2__atom_m2__BP_TZVP.tzvp_cosmo"
    invoke(
        project,
        "turbomole",
        "run",
        RUN,
        "--species",
        "cu2",
        "--level",
        "BP_TZVP",
        "--no-progress",
        ok=False,
    )
    assert manifest_rows(project)[jid][0] == "invalid_output"
    invoke(
        project,
        "turbomole",
        "run",
        RUN,
        "--species",
        "cu2",
        "--level",
        "BP_TZVP",
        "--retry-failed",
        "--no-progress",
    )
    assert manifest_rows(project)[jid][0] == "completed"
    jobdir = project / "runs" / RUN / "turbomole" / "jobs" / jid
    first = (jobdir / "attempts" / "0001" / "control").read_text()
    second = (jobdir / "attempts" / "0002" / "control").read_text()
    assert "$scforbitalshift  automatic=.1" in first
    assert "$scforbitalshift    automatic=.3" in second and "$scfiterlimit    400" in second
    assert "automatic=.1" in (jobdir / "input" / "control").read_text()  # input untouched
    invoke(project, "turbomole", "collect", RUN, "--species", "cu2", "--level", "BP_TZVP")
    man = json.loads((project / "library" / "cosmo" / "BP_TZVP" / "manifest.json").read_text())
    assert man["entries"]["cu2"]["scf_rescue"]["scforbitalshift"] == "automatic=.3"


def test_reharvest_does_not_invalidate_completed_jobs(project, tmp_path):
    import shutil

    setup_evidence(project)
    invoke(project, "turbomole", "prepare", RUN, "--species", "cu2", "--level", "BP_TZVP")
    invoke(
        project, "turbomole", "run", RUN, "--species", "cu2", "--level", "BP_TZVP", "--no-progress"
    )
    # Harvest a different TmoleX project that holds the same native data plus other jobs.
    other = tmp_path / "another-project"
    shutil.copytree(TMOLEX_FIXTURES, other / "copy")
    shutil.copytree(TMOLEX_FIXTURES / "svp", other / "extra")
    res = invoke(project, "turbomole", "harvest", str(other), "--name", "other")
    assert "identical to the registry" in res.output
    res = invoke(project, "turbomole", "prepare", RUN, "--species", "cu2", "--level", "BP_TZVP")
    assert "1 already completed with identical inputs" in res.output
    res = invoke(
        project, "turbomole", "run", RUN, "--species", "cu2", "--level", "BP_TZVP", "--no-progress"
    )
    assert "nothing to run" in res.output
