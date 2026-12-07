"""COSMOtherm input builder, parsers, planner gate and runner (synthetic test double only).

None of these tests shows that the parsers handle native COSMOtherm 2026 files; that needs
an archived native fixture (see docs/development-notes.md, Milestone 2).
"""

import json
import shutil
from pathlib import Path

import pytest
from conftest import install_fake_cosmotherm

from pcb_leaching.config import RunConfig
from pcb_leaching.cosmotherm.extract import extract
from pcb_leaching.cosmotherm.inputs import (
    CompoundLine,
    InputDeck,
    MixtureLine,
    Option,
    quote_path,
    simple_mixture,
)
from pcb_leaching.cosmotherm.outfile import parse_out
from pcb_leaching.cosmotherm.planner import CosmoFile, Software, plan_native
from pcb_leaching.cosmotherm.registry import load_cosmotherm_registry
from pcb_leaching.cosmotherm.runner import RunOptions, prepare, run_jobs
from pcb_leaching.cosmotherm.tabfile import parse_cell, parse_tab
from pcb_leaching.errors import ConfigError
from pcb_leaching.execution.manifest import Manifest
from pcb_leaching.provenance import sha256_file

REG = load_cosmotherm_registry()


def _deck(tmp_path, names=("wat", "cu2")):
    return InputDeck(
        ctd="BP_TZVP_26.ctd",
        parameter_directory=tmp_path / "CTDATA FILES",
        license_directory=tmp_path / "lic",
        title="test # not a comment",
        compounds=[CompoundLine(n, tmp_path / "lib dir" / f"{n}.cosmo") for n in names],
        mixtures=[],
    )


# --- conformer sets (Milestone 5) ----------------------------------------------------------------


def test_conformer_block_renders_native_brackets(tmp_path):
    d = tmp_path / "conf"
    deck = _deck(tmp_path, names=("wat",))
    confs = (d / "mal_c0.cosmo", d / "mal_c1.cosmo", d / "mal_c2.cosmo")
    deck.compounds.append(CompoundLine("mal", confs[0], confs))
    lines = deck.render(REG).splitlines()
    block = [ln for ln in lines if "mal_c" in ln]
    assert len(block) == 3
    assert "comp=mal" in block[0] and block[0].endswith(" [")
    assert "comp=" not in block[1] and not block[1].endswith(("[", "]"))
    assert block[2].endswith(" ]")
    assert deck.index("mal") == 2  # the block is one compound
    with pytest.raises(ConfigError):
        CompoundLine("mal", d / "mal_c0.cosmo", (d / "mal_c0.cosmo",)).lines()


def test_apply_conformer_sets(tmp_path):
    from pcb_leaching.cosmotherm.planner import (
        apply_conformer_sets,
        conformer_set_sha256,
    )

    d = tmp_path / "library" / "conformers" / "BP_TZVP" / "mal"
    d.mkdir(parents=True)
    for k in (0, 1, 2, 10):
        (d / f"mal_c{k}.cosmo").write_text(f"conformer {k}\n")
    (d / "mal_c1.energy").write_text("gas\n")  # not a COSMO file
    files = _files(tmp_path)
    rel = "library/conformers/BP_TZVP/mal"
    out = apply_conformer_sets(files, _run_cfg(conformer_sets={"mal": rel}), tmp_path)
    f = out["BP_TZVP"]["mal"]
    assert [p.name for p in f.conformers] == [f"mal_c{k}.cosmo" for k in (0, 1, 2, 10)]
    assert f.path == f.conformers[0] and f.readiness == "unverified"
    assert f.sha256 == conformer_set_sha256(f.conformers)
    assert out["BP_TZVP"]["wat"] is files["BP_TZVP"]["wat"]  # others untouched
    assert apply_conformer_sets(files, _run_cfg(), tmp_path) is files
    with pytest.raises(ConfigError, match="qualification run"):
        apply_conformer_sets(
            files, _run_cfg("production", conformer_sets={"mal": rel}), tmp_path
        )
    with pytest.raises(ConfigError, match="no mal_c"):
        apply_conformer_sets(files, _run_cfg(conformer_sets={"mal": "nowhere"}), tmp_path)
    one = tmp_path / "one"
    one.mkdir()
    (one / "mal_c0.cosmo").write_text("single\n")
    out = apply_conformer_sets(files, _run_cfg(conformer_sets={"mal": "one"}), tmp_path)
    f = out["BP_TZVP"]["mal"]
    assert f.conformers == () and f.path.name == "mal_c0.cosmo"
    assert f.sha256 == sha256_file(f.path) and f.readiness == "unverified"


def test_conformer_profiles_checked_against_own_areas(tmp_path):
    from pcb_leaching.cosmotherm.extract import _profiles

    a, b = tmp_path / "mal_c0.cosmo", tmp_path / "mal_c1.cosmo"
    a.write_text("$cosmo_data\n  area=  436.65\n")  # 122.27 A^2
    b.write_text("$cosmo_data\n  area=  449.46\n")  # 125.86 A^2
    grid = [round(-3 + 0.1 * i, 1) for i in range(61)]

    def section(path, total):
        head = f"# Sigma profile (s [e/nm^2], p(s)) for {path}"
        return [head] + [f"{g} {total if i == 30 else 0.0}" for i, g in enumerate(grid)]

    (tmp_path / "job.prf").write_text("\n".join(section(a, 122.28) + section(b, 100.0)) + "\n")
    meta = {
        "level": "BP_TZVP",
        "files": [
            {
                "compound": "mal",
                "species_id": "mal",
                "origin": "project",
                "path": str(a),
                "sha256": "set",
                "conformers": [{"path": str(a), "sha256": "x"}, {"path": str(b), "sha256": "y"}],
            }
        ],
    }
    rows, problem = _profiles(tmp_path, meta, "j", "diagnostic")
    assert {r["conformer"] for r in rows} == {"mal_c0.cosmo", "mal_c1.cosmo"}
    assert len(rows) == 2 * 61
    assert "mal (mal_c1.cosmo)" in problem and "mal_c0" not in problem


def test_gate_rechecks_every_conformer(tmp_path):
    from pcb_leaching.cosmotherm.runner import _gate_now

    a, b = tmp_path / "mal_c0.cosmo", tmp_path / "mal_c1.cosmo"
    a.write_text("a\n")
    b.write_text("b\n")
    meta = {
        "level": "BP_TZVP",
        "files": [
            {
                "species_id": "mal",
                "path": str(a),
                "sha256": "set digest",
                "origin": "project",
                "conformers": [
                    {"path": str(a), "sha256": sha256_file(a)},
                    {"path": str(b), "sha256": sha256_file(b)},
                ],
            }
        ],
    }
    assert _gate_now(meta, "qualification", lambda lv, sid: "validated") is None
    b.write_text("changed\n")
    assert "mal_c1.cosmo changed" in _gate_now(meta, "qualification", lambda lv, sid: "validated")


# --- registry and builder ----------------------------------------------------------------------


def test_registry_loads_and_classifies_error_codes():
    assert REG.error_category(35) == "persistent"
    assert REG.error_category(90) == "license"
    assert REG.error_category(4) == "setup"
    assert REG.error_category(999) == "unknown_error"
    assert "awps" not in REG.allowed("global")
    assert "ignore_charge" not in REG.allowed("mixture")


def test_deck_renders_quoted_paths_and_zero_solutes(tmp_path):
    deck = _deck(tmp_path)
    deck.mixtures.append(simple_mixture(deck, 353.15, {"wat": 1.0}, "water"))
    text = deck.render(REG)
    lines = text.splitlines()
    assert lines[0].startswith("ctd=BP_TZVP_26.ctd cdir=")
    assert f'cdir="{(tmp_path / "CTDATA FILES").as_posix()}"' in lines[0]
    assert lines[1] == "unit=SI wtln notempty"
    assert lines[2] == "!! test   not a comment"  # '#' would start a comment
    assert 'f="wat.cosmo"' in lines[3] and "comp=wat" in lines[3]
    assert lines[5] == "tk=353.15 x={1.0 0.0} ctab  # water"


def test_unknown_keywords_are_refused(tmp_path):
    deck = _deck(tmp_path)
    deck.mixtures.append(MixtureLine((Option("tk", "298.15"), Option("IGNORE_CHARGE"))))
    with pytest.raises(ConfigError, match="not in the protocol registry"):
        deck.render(REG)
    deck = _deck(tmp_path)
    deck.global_flags.append("awps")
    with pytest.raises(ConfigError, match="awps"):
        deck.render(REG)


def test_paths_with_input_syntax_characters_are_refused(tmp_path):
    with pytest.raises(ConfigError):
        quote_path(tmp_path / "a#b")
    with pytest.raises(ConfigError):
        quote_path('a"b')
    assert quote_path(tmp_path / "ä b") == f'"{(tmp_path / "ä b").as_posix()}"'


def test_duplicate_and_noncanonical_compound_names(tmp_path):
    with pytest.raises(ConfigError, match="duplicate"):
        _deck(tmp_path, ("wat", "wat")).render(REG)
    with pytest.raises(ConfigError, match="canonical"):
        _deck(tmp_path, ("Water",)).render(REG)


def test_mixture_vector_rejects_unknown_compounds(tmp_path):
    deck = _deck(tmp_path)
    with pytest.raises(ConfigError, match="not in the input"):
        simple_mixture(deck, 298.15, {"mal": 1.0})


# --- parsers ----------------------------------------------------------------------------------


def test_parse_out_layout_from_manual_example(tmp_path):
    p = tmp_path / "x.out"
    p.write_text(
        " Results for mixture  1\n"
        " Temperature                                    :    273.000 K\n"
        " Compound:  1  (propanone)\n"
        " Chemical potential of the compound in the mixture :     -0.89620 kcal/mol\n"
        " Free energy of molecule in mix (E_COSMO+dE+Mu)  : -121263.72041 kcal/mol\n"
        " Compound:  2  (ch2cl2)\n"
        " Chemical potential of the compound in the mixture :     -1.5D+00 kcal/mol\n"
        " WARNING: something to review\n"
    )
    out = parse_out(p)
    assert not out.has_error
    (m,) = out.mixtures
    assert m.temperature_k == 273.0
    assert m.mu == {"propanone": (-0.8962, "kcal/mol"), "ch2cl2": (-1.5, "kcal/mol")}
    assert out.warnings == ["WARNING: something to review"]


def test_parse_out_errors(tmp_path):
    p = tmp_path / "x.out"
    p.write_text("error= 35 :  ERROR: QM computation level differs !\n")
    out = parse_out(p)
    assert out.has_error and out.error_codes == [35]


def test_tab_cells():
    assert parse_cell("NA").value is None
    assert parse_cell("-1.5D+02").value == -150.0
    c = parse_cell("[1.25]")
    assert c.value == 1.25 and c.flagged
    assert parse_cell("nan").value is None


def test_tab_blocks_and_missing_values(tmp_path):
    p = tmp_path / "x.tab"
    p.write_text(
        "Some title line - energies are in kJ/mol\n"
        "x1 x2 G^E ln(gamma1)\n"
        "0.0 1.0 0.0 -1.48\n"
        "0.5 0.5 -0.2 NA\n"
        "\n"
        "Another table\n"
        "Nr Compound Mu\n"
        "1 water -12.5\n"
        "2 cu2_4_cl [3.0]\n"
    )
    tab = parse_tab(p)
    assert len(tab.blocks) == 2
    b0, b1 = tab.blocks
    assert b0.title == ["Some title line - energies are in kJ/mol"]
    assert b0.rows[1][3].value is None
    recs = b1.records()
    assert recs[1]["Compound"].text == "cu2_4_cl" and recs[1]["Mu"].flagged
    assert not tab.unparsed


# --- planner gate -------------------------------------------------------------------------------


# A native COSMO file, used where a test needs a readable geometry (benchmark geometry check).
NATIVE_COSMO = (
    Path(__file__).parents[1] / "fixtures/turbomole/tmolex_2026/svp/ag1/job_0001/job_0001.cosmo"
)


def _files(
    tmp_path,
    readiness="unverified",
    species=("wat", "ch", "cl", "mal", "h2o2", "cu2"),
    native=(),
):
    out = {}
    d = tmp_path / "lib" / "BP_TZVP"
    d.mkdir(parents=True, exist_ok=True)
    for sid in species:
        p = d / f"{sid}.cosmo"
        if sid in native:
            shutil.copyfile(NATIVE_COSMO, p)
        else:
            p.write_text(f"synthetic {sid}\n")
        out[sid] = CosmoFile(
            sid,
            "BP_TZVP",
            p,
            sha256_file(p),
            readiness,
            "project",
            "full" if readiness == "validated" else None,
            "y",
        )
    return {"BP_TZVP": out}


def _software(tmp_path, exe=None):
    return Software(
        executable=exe or tmp_path / "cosmotherm",
        executable_sha256="x",
        parameter_directory=tmp_path / "CTDATA-FILES",
        license_directory=tmp_path / "licensefiles",
        cosmobase_directory=None,
        ctd={"BP_TZVP": "BP_TZVP_26.ctd"},
        ctd_sha256={"BP_TZVP": "y"},
    )


def _run_cfg(purpose="qualification", **kw):
    return RunConfig(
        name="t",
        levels=["BP_TZVP"],
        solvents={"formulations": ["s02_mal"], "include_generated_variants": True},
        species={"ids": ["wat", "ch", "cl", "mal", "h2o2", "cu2"]},
        modes={
            "affinity": True,
            "transfer": True,
            "sigma_potential": True,
            "idac": True,
            "salt": True,
        },
        references=["water"],
        composition_study={"dry": True, "hydrated": True, "hydrogen_peroxide": True},
        allow_provisional_compositions=True,
        purpose=purpose,
        **kw,
    )


def _plan(tmp_path, lib, resolver, purpose="qualification", readiness="unverified", **kw):
    return plan_native(
        run_cfg=_run_cfg(purpose),
        lib=lib,
        resolver=resolver,
        registry=REG,
        software=kw.pop("software", None) or _software(tmp_path),
        files=_files(tmp_path, readiness),
        species_ids=["wat", "ch", "cl", "mal", "h2o2", "cu2"],
        levels=["BP_TZVP"],
        **kw,
    )


def test_production_run_blocks_unverified_files(tmp_path, lib, resolver):
    plan = _plan(tmp_path, lib, resolver, purpose="production")
    assert plan.jobs and all(j.status == "blocked" for j in plan.jobs)
    assert all("readiness 'unverified'" in r for r in plan.excluded["BP_TZVP"].values())
    plan = _plan(tmp_path, lib, resolver, purpose="production", readiness="validated")
    assert any(j.status == "ready" for j in plan.jobs)
    # A CTD that changed after qualification makes the validated files stale.
    sw = Software(**{**_software(tmp_path).__dict__, "ctd_sha256": {"BP_TZVP": "changed"}})
    plan = _plan(tmp_path, lib, resolver, purpose="production", readiness="validated", software=sw)
    assert all("since qualification" in r for r in plan.excluded["BP_TZVP"].values())


def test_qualification_plan_media_and_dependencies(tmp_path, lib, resolver):
    plan = _plan(tmp_path, lib, resolver)
    ids = {j.job_id: j for j in plan.jobs}
    media = {m.medium_id for m in plan.media}
    assert media == {"s02_mal.reported", "s02_mal.A_dry", "s02_mal.B_water", "ref_water@353.15K"}
    aff = ids["BP_TZVP.affinity.ref_water_353-15K"]
    assert aff.status == "ready"
    assert set(aff.depends_on) == {
        f"BP_TZVP.probe.{s}" for s in ("wat", "ch", "cl", "mal", "h2o2", "cu2")
    }
    assert "spot" in aff.inp_text.splitlines()[1]
    assert ids["BP_TZVP.probe.cu2"].expect["probe_sha256"]
    # A missing parameter file blocks every job at that level.
    sw = _software(tmp_path)
    sw = Software(**{**sw.__dict__, "ctd_sha256": {}})
    plan = _plan(tmp_path, lib, resolver, software=sw)
    assert all(j.status == "blocked" and "not found" in j.reason for j in plan.jobs)


def test_failed_probe_excludes_species_but_license_failure_does_not(tmp_path, lib, resolver):
    files = _files(tmp_path)
    sha = files["BP_TZVP"]["cu2"].sha256
    bad = {
        "BP_TZVP.probe.cu2": {
            "kind": "probe",
            "status": "failed",
            "level": "BP_TZVP",
            "reason": "persistent: COSMOtherm error 44",
            "probe_sha256": sha,
        }
    }
    plan = _plan(tmp_path, lib, resolver, previous=bad)
    assert "native probe failed" in plan.excluded["BP_TZVP"]["cu2"]
    bad["BP_TZVP.probe.cu2"]["reason"] = "license: COSMOtherm error 90"
    plan = _plan(tmp_path, lib, resolver, previous=bad)
    assert "cu2" not in plan.excluded["BP_TZVP"]


# --- runner end to end with the synthetic executable --------------------------------------------


def _run(tmp_path, lib, resolver, mode="ok"):
    exe = install_fake_cosmotherm(tmp_path / "ct", mode)
    plan = _plan(tmp_path, lib, resolver, software=_software(tmp_path, exe))
    run_dir = tmp_path / "run"
    with Manifest(run_dir / "manifest.sqlite") as m:
        prepare(plan, run_dir, m)
        counts = run_jobs(
            run_dir=run_dir,
            manifest=m,
            executable=exe,
            registry=REG,
            opts=RunOptions(workers=2, purpose="qualification"),
            readiness_now=lambda lv, sid: "unverified",
        )
        report = extract(run_dir, m, lib, "t")
        rows = {j.job_id: j for j in m.jobs("cosmotherm")}
    return counts, report, rows, run_dir


def test_end_to_end_with_synthetic_executable(tmp_path, lib, resolver):
    counts, report, rows, run_dir = _run(tmp_path, lib, resolver)
    ready = [j for j in rows.values() if j.kind != "benchmark"]  # no COSMObase configured
    assert counts == {"completed": len(ready)}
    assert all(j.status == "blocked" for j in rows.values() if j.kind == "benchmark")
    probe = rows["BP_TZVP.probe.cu2"]
    assert probe.result["warnings"] == ["WARNING: synthetic warning for test purposes"]
    assert report["tab_crosscheck"]["disagree"] == 0
    assert report["tab_crosscheck"]["agree"] == report["chemical_potentials"]
    assert report["scope"] == ["diagnostic"]
    assert report["sigma_profiles"] > 0 and report["sigma_profile_problems"] == []
    assert report["adapter_problems"] == []
    assert report["activity_coefficients"] > 0 and report["sigma_potentials"] == 4
    assert report["salt_affinities"] > 0
    assert report["salt_reconstruction"]["disagree"] == 0
    assert report["salt_reconstruction"]["agree"] == report["salt_affinities"]
    assert report["salt_transfer"] > 0
    assert report["messages"]["BP_TZVP"]["unclassified"]["qualification"] == "review"
    gam = (run_dir / "cosmo-rs/extracted/activity_coefficients.csv").read_text()
    assert "infinite dilution in the solvent" in gam  # ions flagged as not usable
    assert report["transfer"] > 0 and report["composition_effects"] > 0
    effects = (run_dir / "cosmo-rs/extracted/composition_effects.csv").read_text()
    assert "water_effect" in effects and "peroxide_effect" in effects
    assert (run_dir / probe.result["attempt_dir"] / "job.prf").is_file()


@pytest.mark.parametrize(
    ("mode", "status", "reason"),
    [
        ("error35", "failed", "persistent: COSMOtherm error 35"),
        ("kcal", "invalid_output", "energy units"),
        ("missing_tab", "invalid_output", "missing or empty job.tab"),
        ("nonzero", "failed", "process_failed"),
    ],
)
def test_failures_are_classified_and_dependents_blocked(
    tmp_path, lib, resolver, mode, status, reason
):
    _counts, _report, rows, _ = _run(tmp_path, lib, resolver, mode)
    aff = rows["BP_TZVP.affinity.ref_water_353-15K"]
    if mode == "missing_tab":
        assert rows["BP_TZVP.probe.cu2"].status == "completed"  # probes have no .tab requirement
        assert aff.status == status and reason in aff.reason
    else:
        probe = rows["BP_TZVP.probe.cu2"]
        assert probe.status == status and reason in probe.reason
        assert aff.status == "blocked" and aff.reason.startswith("dependency")


def test_tab_disagreement_is_reported(tmp_path, lib, resolver):
    _c, report, _rows, _ = _run(tmp_path, lib, resolver, "tab_disagree")
    assert report["tab_crosscheck"]["disagree"] > 0


def test_gate_rechecked_before_execution(tmp_path, lib, resolver):
    exe = install_fake_cosmotherm(tmp_path / "ct")
    plan = _plan(tmp_path, lib, resolver, software=_software(tmp_path, exe))
    run_dir = tmp_path / "run"
    with Manifest(run_dir / "manifest.sqlite") as m:
        prepare(plan, run_dir, m)
        (tmp_path / "lib" / "BP_TZVP" / "cu2.cosmo").write_text("changed\n")
        run_jobs(
            run_dir=run_dir,
            manifest=m,
            executable=exe,
            registry=REG,
            opts=RunOptions(purpose="qualification"),
            readiness_now=lambda lv, sid: "unverified",
        )
        assert "changed since planning" in m.get("BP_TZVP.probe.cu2").reason
        assert m.get("BP_TZVP.probe.cu2").status == "blocked"
        meta = json.loads(
            (run_dir / m.get("BP_TZVP.probe.wat").workdir / "metadata.json").read_text()
        )
        assert meta["purpose"] == "qualification"
    # Production purpose with unverified files is refused at execution time too.
    shutil.rmtree(run_dir)
    (tmp_path / "lib").rename(tmp_path / "lib_old")
    plan = _plan(tmp_path, lib, resolver, software=_software(tmp_path, exe))
    with Manifest(run_dir / "manifest.sqlite") as m:
        prepare(plan, run_dir, m)
        run_jobs(
            run_dir=run_dir,
            manifest=m,
            executable=exe,
            registry=REG,
            opts=RunOptions(purpose="production"),
            readiness_now=lambda lv, sid: "unverified",
        )
        assert all(j.status == "blocked" for j in m.jobs("cosmotherm"))
    assert Path(tmp_path / "lib_old").is_dir()


# --- CLI -----------------------------------------------------------------------------------------


def test_cli_plan_prepare_without_library_blocks_everything(tmp_path):
    from click.testing import CliRunner

    from pcb_leaching.cli import cli

    root = tmp_path / "proj"
    (root / "configs").mkdir(parents=True)
    shutil.copy(Path(__file__).parents[2] / "configs" / "pilot.yaml", root / "configs")
    exe = install_fake_cosmotherm(tmp_path / "ct")
    (root / "config.yaml").write_text(
        "software:\n  cosmotherm:\n"
        f"    executable: {exe}\n"
        f"    parameter_directory: {tmp_path / 'ct' / 'CTDATA-FILES'}\n"
        f"    license_directory: {tmp_path / 'ct' / 'licensefiles'}\n"
    )
    r = CliRunner().invoke(
        cli, ["--project-root", str(root), "cosmo-rs", "plan", "pilot", "--json"]
    )
    assert r.exit_code == 0, r.output
    data = json.loads(r.output)
    assert data["purpose"] == "qualification"
    assert data["native_jobs"] == 0 and data["blocked_jobs"] > 0
    r = CliRunner().invoke(cli, ["--project-root", str(root), "cosmo-rs", "prepare", "pilot"])
    assert r.exit_code == 0, r.output
    r = CliRunner().invoke(
        cli, ["--project-root", str(root), "cosmo-rs", "run", "pilot", "--dry-run"]
    )
    assert r.exit_code == 0 and "nothing started" in r.output


def test_crosscheck_tolerance_follows_printed_precision():
    from pcb_leaching.cosmotherm.extract import _half_ulp

    assert _half_ulp("-12.34") == pytest.approx(0.005)
    assert _half_ulp("[1.25]") == pytest.approx(0.005)
    assert _half_ulp("-0.4800000000000000E+01") == pytest.approx(0.5e-16 * 10)
    assert _half_ulp("3") == 0.5


# --- first native COSMOtherm 2026 output (license lines redacted) ---------------------------------

NATIVE = Path(__file__).parents[1] / "fixtures" / "cosmotherm" / "2026" / "probe_wat_bp_tzvp"


def test_native_out_file():
    out = parse_out(NATIVE / "job.out")
    assert not out.has_error and out.warnings == [] and out.unplaced == []
    assert (out.program, out.build) == ("2026", "26.0.0 [b3127fd7c5]")
    assert out.ctd_read == "BP_TZVP_26.ctd"
    assert "BP_TZVP_25.ctd" in out.ctd_info  # the 26 file's own header names release 25
    (m,) = out.mixtures
    assert m.temperature_k == 298.15
    assert m.mu == {"wat": (15.2152, "kJ/mol")}
    assert m.free_energy == {"wat": (-200777.04774, "kJ/mol")}
    assert any("No gas phase energy" in n for n in out.notes)


def test_native_tab_file():
    from pcb_leaching.cosmotherm.extract import _tab_area_nm2, _tab_mu

    tab = parse_tab(NATIVE / "job.tab")
    assert tab.unparsed == []
    ctab, prof = tab.blocks
    assert ctab.job_index == 1
    assert ctab.meta["property"] == "Mixture - compound properties"
    assert ctab.meta["settings"].startswith("T= 298.15 K")
    assert "mu" in ctab.header and "E_COSMO+dE+Mu" in ctab.header
    assert prof.meta["property"] == "Sigma profiles p(s)"
    assert prof.header == ["s", "p(1)"] and len(prof.rows) == 61
    mus, note = _tab_mu(NATIVE / "job.tab", 1)
    assert note == "ok" and mus[0]["wat"][0] == 15.2152
    assert _tab_area_nm2(NATIVE / "job.tab") == {"wat": 0.4307}


def test_native_prf_and_area_normalization():
    from pcb_leaching.cosmotherm.extract import read_prf

    ((key, points),) = read_prf(NATIVE / "job.prf").items()
    assert key == "<PROJECT>/library/cosmo/BP_TZVP/wat.cosmo"
    assert len(points) == 61 and points[0][0] == -3.0 and points[-1][0] == 3.0
    assert sum(p for _, p in points) == pytest.approx(43.07, rel=1e-3)  # Area 0.43070 nm^2


def test_native_job_status_and_full_validation(tmp_path):
    from pcb_leaching.cosmotherm.runner import job_status_problem, validate_attempt

    assert job_status_problem(NATIVE / "job_status.xml") is None
    adir = tmp_path / "a"
    shutil.copytree(NATIVE, adir)
    meta = {
        "kind": "probe",
        "ctd": "BP_TZVP_26.ctd",
        "expect": {"mixtures": [{"T_K": 298.15, "compounds": ["wat"]}], "sigma_profile": True},
    }
    status, reason, result = validate_attempt(adir, meta, 0, REG)
    assert (status, reason) == ("completed", "")
    assert result["mu_kj_mol"] == [{"wat": 15.2152}]
    status, reason, _ = validate_attempt(adir, {**meta, "ctd": "BP_TZVPD_FINE_26.ctd"}, 0, REG)
    assert status == "invalid_output" and "parameter file" in reason
    xml = adir / "job_status.xml"
    xml.write_text(
        xml.read_text().replace("<status>finished</status>", "<status>running</status>", 1)
    )
    status, reason, _ = validate_attempt(adir, meta, 0, REG)
    assert status == "invalid_output" and "job status" in reason


# --- native adapters (BP_TZVP pilot outputs, 2026-12-04) ------------------------------------

FIX = NATIVE.parent


def test_native_tables_parse_completely():
    for d in sorted(FIX.iterdir()):
        tab = parse_tab(d / "job.tab")
        assert tab.unparsed == [], d.name
        assert all(
            b.job_index is not None or "Sigma" in b.meta.get("property", "") for b in tab.blocks
        ), d.name


def test_native_gamma_ions_zero_neutrals_not():
    from pcb_leaching.cosmotherm.adapters import read_gamma

    g = read_gamma(FIX / "gamma_s02_reported_bp_tzvp" / "job.tab", 1)
    assert g["ch"] == g["cl"] == g["cu2_4_cl"] == 0.0  # ions: reference is infinite dilution
    assert g["mal"] == pytest.approx(-3.24316246)
    assert g["cu2_2_cl"] == pytest.approx(4.32615093)


def test_native_salt_mu_solv_equals_sum_of_affinity_mu():
    from pcb_leaching.cosmotherm.adapters import read_salts
    from pcb_leaching.cosmotherm.extract import _tab_mu

    for salt_dir, aff_dir in (
        ("salt_s02_reported_bp_tzvp", "affinity_s02_reported_bp_tzvp"),
        ("salt_water_353_bp_tzvp", "affinity_water_353_bp_tzvp"),
    ):
        salts = read_salts(FIX / salt_dir / "job.tab")
        (mu,), _ = _tab_mu(FIX / aff_dir / "job.tab", 1)
        assert len(salts) == 7  # the two one-component "salts" produced no salt table
        for r in salts.values():
            recon = sum(k * mu[c][0] for c, k in r.components.items())
            assert recon == pytest.approx(r.values["mu(solv)"], abs=3e-5), r.native_name
    s = read_salts(FIX / "salt_s02_reported_bp_tzvp" / "job.tab")
    assert s[6].components == {"ch": 2, "cu2_4_cl": 1}
    assert "Correction for solvent as part of solute salt applied" in s[6].general


def test_native_old_salt_job_with_one_component_salt_is_rejected():
    from pcb_leaching.cosmotherm.runner import validate_attempt

    d = FIX / "salt_s02_reported_bp_tzvp"
    meta = json.loads((d / "metadata.json").read_text())
    status, reason, _ = validate_attempt(d, meta, 0, REG)
    assert status == "invalid_output" and "salt computation" in reason


def test_native_affinity_and_gamma_validate(tmp_path):
    from pcb_leaching.cosmotherm.runner import validate_attempt

    for name in (
        "affinity_s02_reported_bp_tzvp",
        "gamma_s02_reported_bp_tzvp",
        "probe_cu2_bp_tzvp",
        "benchmark_cl_bp_tzvp",
    ):
        meta = json.loads((FIX / name / "metadata.json").read_text())
        status, reason, result = validate_attempt(FIX / name, meta, 0, REG)
        assert (status, reason) == ("completed", ""), name
    assert result["mu_kj_mol"][0]["cl"] == result["mu_kj_mol"][0]["ref_cl"] == -23.79477


def test_native_pot_and_message_rules():
    from pcb_leaching.cosmotherm.adapters import read_pot
    from pcb_leaching.cosmotherm.registry import classify_message

    settings, pts = read_pot(FIX / "affinity_s02_reported_bp_tzvp" / "job.pot")
    assert settings.startswith("T= 353.15 K") and len(pts) == 61
    assert pts[0] == (-3.0, -228.523)
    for name in sorted(p.name for p in FIX.iterdir()):
        out = parse_out(FIX / name / "job.out")
        for line in out.warnings + out.notes:
            assert classify_message(REG, line) is not None, (name, line)


def test_native_benchmark_cl_passes_agreed_tolerances():
    from pcb_leaching.cosmotherm.extract import _judge_benchmarks, _profiles, _tab_props

    d = FIX / "benchmark_cl_bp_tzvp"
    meta = json.loads((d / "metadata.json").read_text())
    profiles, problem = _profiles(d, meta, "b", "diagnostic")
    assert problem is None
    (mix,) = parse_out(d / "job.out").mixtures
    bench = [
        {
            "job_id": "b",
            "species_id": "cl",
            "level": "BP_TZVP",
            "delta_kj_mol": mix.mu["cl"][0] - mix.mu["ref_cl"][0],
        }
    ]
    _judge_benchmarks(bench, {"b": _tab_props(d / "job.tab")}, profiles, REG)
    assert bench[0]["verdict"] == "pass"
    assert bench[0]["sigma_profile_l1_rel_area"] < 0.01
    bench[0]["delta_kj_mol"] = 0.02
    _judge_benchmarks(bench, {"b": _tab_props(d / "job.tab")}, profiles, REG)
    assert bench[0]["verdict"] == "fail: mu"


def _cl_bench():
    from pcb_leaching.cosmotherm.extract import _profiles, _tab_props

    d = FIX / "benchmark_cl_bp_tzvp"
    meta = json.loads((d / "metadata.json").read_text())
    profiles, _ = _profiles(d, meta, "b", "diagnostic")
    (mix,) = parse_out(d / "job.out").mixtures
    bench = [
        {
            "job_id": "b",
            "species_id": "cl",
            "level": "BP_TZVP",
            "delta_kj_mol": mix.mu["cl"][0] - mix.mu["ref_cl"][0],
        }
    ]
    return bench, {"b": _tab_props(d / "job.tab")}, profiles


def test_benchmark_with_matched_geometry_keeps_verdict():
    from pcb_leaching.cosmotherm.extract import _judge_benchmarks

    bench, props, profiles = _cl_bench()
    _judge_benchmarks(bench, props, profiles, REG, {"b": {"max_dev_a": 0.0, "note": ""}})
    assert bench[0]["verdict"] == "pass"
    assert bench[0]["comparison"].startswith("protocol equivalence")


def test_different_geometry_is_a_sensitivity_comparison_without_verdict():
    from pcb_leaching.cosmotherm.extract import _judge_benchmarks

    bench, props, profiles = _cl_bench()
    bench[0]["delta_kj_mol"] = 8.3  # would fail as a benchmark
    _judge_benchmarks(bench, props, profiles, REG, {"b": {"max_dev_a": 0.2, "note": ""}})
    assert bench[0]["verdict"] == "not applicable: geometry differs"
    assert bench[0]["comparison"].startswith("scientific sensitivity comparison")
    bench, props, profiles = _cl_bench()
    _judge_benchmarks(bench, props, profiles, REG, {"b": {"max_dev_a": None, "note": "x"}})
    assert bench[0]["verdict"].startswith("incomplete: geometry")


def test_geometry_match_reads_cosmo_files(tmp_path):
    from pcb_leaching.cosmotherm.extract import _geometry_match

    t = Path(__file__).parents[1] / "fixtures" / "turbomole" / "tmolex_2026"
    ag, fe = t / "svp/ag1/job_0001/job_0001.cosmo", t / "fine17/fe3/job_0001/out_fine.cosmo"

    def meta(a, b):
        return {
            "files": [{"compound": "x", "path": str(a)}, {"compound": "ref_x", "path": str(b)}],
            "expect": {"pair": ["x", "ref_x"]},
        }

    assert _geometry_match(meta(ag, ag))["max_dev_a"] == 0.0
    assert _geometry_match(meta(ag, fe))["note"] == "different atoms"
    assert _geometry_match(meta(ag, t / "missing.cosmo"))["max_dev_a"] is None
    bad = tmp_path / "bad.cosmo"
    bad.write_text("not a cosmo file\n")
    assert _geometry_match(meta(ag, bad))["max_dev_a"] is None


# --- qualification ------------------------------------------------------------------------------


def test_qualify_applies_benchmarks_messages_and_policy(tmp_path, lib, resolver):
    from pcb_leaching.cosmotherm.qualify import load_policy, overlay, qualify

    exe = install_fake_cosmotherm(tmp_path / "ct", "clean")
    cb = tmp_path / "cosmobase" / "BP-TZVP-COSMO"
    cb.mkdir(parents=True)
    # Benchmark pairs need readable, matching geometries (same native file on both sides).
    shutil.copyfile(NATIVE_COSMO, cb / "h2o_c0.cosmo")
    shutil.copyfile(NATIVE_COSMO, cb / "cl_anion_c0.cosmo")
    sw = Software(
        **{**_software(tmp_path, exe).__dict__, "cosmobase_directory": tmp_path / "cosmobase"}
    )
    files = _files(tmp_path, native=("wat", "cl"))
    plan = plan_native(
        run_cfg=_run_cfg(),
        lib=lib,
        resolver=resolver,
        registry=REG,
        software=sw,
        files=files,
        species_ids=["wat", "ch", "cl", "mal", "h2o2", "cu2"],
        levels=["BP_TZVP"],
    )
    run_dir = tmp_path / "run"
    readiness = {
        "BP_TZVP": {
            sid: {
                "cosmo_file": f.path.name,
                "cosmo_sha256": f.sha256,
                "readiness": "unverified",
                "candidate_id": "c",
            }
            for sid, f in files["BP_TZVP"].items()
        }
    }
    with Manifest(run_dir / "manifest.sqlite") as m:
        prepare(plan, run_dir, m)
        run_jobs(
            run_dir=run_dir,
            manifest=m,
            executable=exe,
            registry=REG,
            opts=RunOptions(workers=2, purpose="qualification"),
            readiness_now=lambda lv, sid: "unverified",
        )
        doc = qualify(
            run_dir=run_dir,
            manifest=m,
            lib=lib,
            run_name="t",
            registry=REG,
            policy=load_policy(),
            readiness=readiness,
            ctd={"BP_TZVP": "BP_TZVP_26.ctd"},
            ctd_sha256={"BP_TZVP": "y"},
            library_dir=tmp_path / "library",
        )
        from pcb_leaching.cosmotherm.report import write_report

        rep = write_report(run_dir, m, "t", "qualification", tmp_path / "library").read_text()
    assert "relative_same_species" in rep and "| pass |" in rep
    assert "All results are diagnostic" in rep
    e = doc["entries"]["BP_TZVP"]
    assert doc["levels"]["BP_TZVP"]["qualified"]
    assert e["wat"]["status"] == "validated" and e["wat"]["scope"] == "full"
    assert e["cu2"]["status"] == "validated" and e["cu2"]["scope"] == "relative_same_species"
    assert e["cu2"]["modes"]["idac"][0] == "unsupported"
    assert e["cu2"]["modes"]["salt"][0] == "validated"
    assert e["mal"]["modes"]["idac"][0] == "validated"
    assert e["mal"]["modes"]["salt"][0] == "unsupported"
    # A message repeated in every job that names the species is recorded once.
    for ent in e.values():
        assert len(ent["notes"]) == len(set(ent["notes"]))
        assert len(ent["reasons"]) == len(set(ent["reasons"]))
    assert e["cu2"]["notes"].count("metal_low_quality_parameters -> relative_same_species") == 1
    rows = (tmp_path / "library" / "compatibility" / "compatibility.csv").read_text()
    assert "relative_same_species" in rows
    # Overlay: validated only for the same bytes.
    r = overlay(
        {"BP_TZVP": {k: dict(v) for k, v in readiness["BP_TZVP"].items()}}, tmp_path / "library"
    )
    assert r["BP_TZVP"]["cu2"]["readiness"] == "validated"
    changed = {"BP_TZVP": {"cu2": {**readiness["BP_TZVP"]["cu2"], "cosmo_sha256": "other"}}}
    assert overlay(changed, tmp_path / "library")["BP_TZVP"]["cu2"]["readiness"] == "unverified"


def test_qualify_without_benchmarks_leaves_level_unqualified(tmp_path, lib, resolver):
    from pcb_leaching.cosmotherm.qualify import load_policy, qualify

    _c, _r, _rows, run_dir = _run(tmp_path, lib, resolver, "clean")
    files = _files(tmp_path)
    readiness = {
        "BP_TZVP": {
            sid: {"cosmo_file": f.path.name, "cosmo_sha256": f.sha256, "readiness": "unverified"}
            for sid, f in files["BP_TZVP"].items()
        }
    }
    with Manifest(run_dir / "manifest.sqlite") as m:
        doc = qualify(
            run_dir=run_dir,
            manifest=m,
            lib=lib,
            run_name="t",
            registry=REG,
            policy=load_policy(),
            readiness=readiness,
            ctd={"BP_TZVP": "BP_TZVP_26.ctd"},
            ctd_sha256={"BP_TZVP": "y"},
            library_dir=tmp_path / "library",
        )
    assert not doc["levels"]["BP_TZVP"]["qualified"]
    assert all(v["status"] == "unverified" for v in doc["entries"]["BP_TZVP"].values())


def test_cli_plan_purpose_override(tmp_path):
    from click.testing import CliRunner

    from pcb_leaching.cli import cli

    root = tmp_path / "proj"
    (root / "configs").mkdir(parents=True)
    shutil.copy(Path(__file__).parents[2] / "configs" / "pilot.yaml", root / "configs")
    exe = install_fake_cosmotherm(tmp_path / "ct")
    (root / "config.yaml").write_text(
        "software:\n  cosmotherm:\n"
        f"    executable: {exe}\n"
        f"    parameter_directory: {tmp_path / 'ct' / 'CTDATA-FILES'}\n"
        f"    license_directory: {tmp_path / 'ct' / 'licensefiles'}\n"
    )
    r = CliRunner().invoke(
        cli,
        [
            "--project-root",
            str(root),
            "cosmo-rs",
            "plan",
            "pilot",
            "--purpose",
            "production",
            "--json",
        ],
    )
    assert r.exit_code == 0, r.output
    assert json.loads(r.output)["purpose"] == "production"


def test_perce_kekule_message_is_classified_and_covered_by_policy():
    from pcb_leaching.cosmotherm.qualify import load_policy
    from pcb_leaching.cosmotherm.registry import classify_message, load_cosmotherm_registry

    rule = classify_message(
        load_cosmotherm_registry(), "COSMOperce WARNING: no kekule structure found: al3_x !"
    )
    assert rule is not None and rule.id == "perce_no_kekule_structure"
    assert load_policy().data.message_rules[rule.id]["BP_TZVP"] == "not_used_at_level"


def test_au_radius_note_is_classified_but_held():
    from pcb_leaching.cosmotherm.qualify import load_policy
    from pcb_leaching.cosmotherm.registry import classify_message, load_cosmotherm_registry

    rule = classify_message(
        load_cosmotherm_registry(),
        "Note: Radius for Element Au in compound 10 conformer 1 differs from the default "
        "COSMOradius.",
    )
    assert rule is not None and rule.id == "cosmo_radius_differs_from_default"
    # No policy entry at BP_TZVP: affected files stay unverified there (held until BIOVIA
    # answers). At BP_TZVP_MR the note is expected (literature radii, decision 2026-12-07).
    assert "BP_TZVP" not in load_policy().data.message_rules[rule.id]


def test_sensitivity_level_runs_only_in_qualification_runs(tmp_path, lib, resolver):
    files = {"BP_TZVP_KR": dict(_files(tmp_path, "unverified")["BP_TZVP"])}
    sw = Software(
        **{
            **_software(tmp_path).__dict__,
            "ctd": {"BP_TZVP_KR": "BP_TZVP_26.ctd"},
            "ctd_sha256": {"BP_TZVP_KR": "y"},
        }
    )
    ids = ["wat", "ch", "cl", "mal", "h2o2", "cu2"]
    for purpose in ("production", "qualification"):
        plan = plan_native(
            run_cfg=_run_cfg(purpose).model_copy(update={"levels": ["BP_TZVP_KR"]}),
            lib=lib,
            resolver=resolver,
            registry=REG,
            software=sw,
            files=files,
            species_ids=ids,
            levels=["BP_TZVP_KR"],
        )
        if purpose == "production":
            assert plan.jobs and all(j.status == "blocked" for j in plan.jobs)
            assert any("sensitivity level" in j.reason for j in plan.jobs)
        else:
            assert any(j.status == "ready" for j in plan.jobs)


def test_literature_radius_note_is_expected_only_for_listed_metals():
    from pcb_leaching.cosmotherm.qualify import _literature_radius_element, load_policy

    policy = load_policy()
    rules = policy.data.message_rules["cosmo_radius_differs_from_default"]
    assert rules == {"BP_TZVP_MR": "expected_literature_radius"}  # never at BP_TZVP
    msg = "Radius for Element {} in compound x differs from the default COSMOradius"
    assert _literature_radius_element(msg.format("Au"))
    assert _literature_radius_element(msg.format("cu"))
    assert not _literature_radius_element(msg.format("O"))
    assert not _literature_radius_element("unrelated message")
