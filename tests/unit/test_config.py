from pathlib import Path

import pytest

from pcb_leaching.config import (
    RunConfig,
    canonical_level,
    find_project_root,
    load_project_config,
    load_run_config,
    resolve_software,
    run_config_path,
)
from pcb_leaching.errors import ConfigError

REPO = Path(__file__).resolve().parents[2]


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def test_example_and_run_configs_validate():
    loaded = load_project_config(config_path=REPO / "config.example.yaml")
    assert loaded.config.levels["BP_TZVP"].parameterization == "BP_TZVP_26.ctd"
    expected = {"pilot": ["BP_TZVP", "BP_TZVPD_FINE"], "initial-screening": ["BP_TZVP"]}
    for name, levels in expected.items():
        run = load_run_config(run_config_path(REPO, name))
        assert run.levels == levels


def test_unknown_keys_rejected(tmp_path):
    cfg = _write(tmp_path / "config.yaml", "software:\n  turbomol:\n    root: /x\n")
    with pytest.raises(ConfigError):
        load_project_config(config_path=cfg)


def test_relative_paths_anchor_to_config_dir_with_spaces_and_unicode(tmp_path):
    base = tmp_path / "my projekt ż"
    cfg = _write(
        base / "config.yaml", "software:\n  cosmotherm:\n    executable: bin dir/cosmotherm\n"
    )
    loaded = load_project_config(config_path=cfg)
    assert (
        loaded.config.software.cosmotherm.executable == (base / "bin dir" / "cosmotherm").resolve()
    )
    assert loaded.root == base.resolve()


def test_precedence(tmp_path):
    cfg = _write(
        tmp_path / "config.yaml",
        f"software:\n  turbomole:\n    root: {(tmp_path / 'tm').as_posix()}\n",
    )
    project = load_project_config(config_path=cfg).config
    env = {"PCB_LEACHING_TURBODIR": "/env/tm", "PCB_LEACHING_COSMOTHERM_EXECUTABLE": "/env/ct"}
    run = RunConfig.model_validate(
        {"name": "r", "levels": ["tzvp"], "software": {"turbomole": {"root": "/run/tm"}}}
    )
    res = resolve_software(project, env=env, system="Darwin")
    assert (res["turbomole_root"].source, Path(res["turbomole_root"].value)) == (
        "project",
        (tmp_path / "tm").resolve(),
    )
    assert res["cosmotherm_executable"].source == "env:PCB_LEACHING_COSMOTHERM_EXECUTABLE"
    assert res["cosmotherm_parameter_directory"].source == "default"
    assert (
        resolve_software(project, run=run, env=env, system="Darwin")["turbomole_root"].source
        == "run"
    )
    over = resolve_software(
        project, run=run, env=env, system="Darwin", overrides={"turbomole_root": tmp_path}
    )
    assert over["turbomole_root"].source == "override"
    from pcb_leaching.config import ProjectConfig

    linux = resolve_software(ProjectConfig(), env={}, system="Linux")
    assert all(v.source == "unset" for v in linux.values())
    with pytest.raises(ConfigError):
        resolve_software(project, overrides={"bogus": tmp_path}, system="Darwin")


def test_windows_defaults_only_candidate_root():
    from pcb_leaching.config import ProjectConfig

    res = resolve_software(ProjectConfig(), env={}, system="Windows")
    assert res["turbomole_root"].source == "default"
    assert "TmoleX2026" in str(res["turbomole_root"].value)
    assert res["cosmotherm_executable"].source == "unset"


def test_run_config_rules():
    assert RunConfig.model_validate({"name": "a", "levels": ["fine", "svp"]}).levels == [
        "BP_TZVPD_FINE",
        "BP_SVP_AM1",
    ]
    bad = [
        {"name": "a", "levels": []},
        {"name": "a", "levels": ["tzvp", "BP_TZVP"]},
        {"name": "a", "levels": ["BP_DEF2"]},
        {"name": "../x", "levels": ["tzvp"]},
        {"name": "a", "levels": ["tzvp"], "modes": {"redox": True}},
        {"name": "a", "levels": ["tzvp"], "modes": {"afinity": True}},
    ]
    for data in bad:
        with pytest.raises((ValueError, ConfigError)):
            RunConfig.model_validate(data)


def test_canonical_level():
    assert canonical_level("BP-TZVPD-FINE") == "BP_TZVPD_FINE"
    with pytest.raises(ConfigError):
        canonical_level("BP_SVP")


def test_project_root_discovery(tmp_path):
    _write(tmp_path / "proj" / "config.yaml", "{}\n")
    deep = tmp_path / "proj" / "a" / "b"
    deep.mkdir(parents=True)
    assert find_project_root(deep) == (tmp_path / "proj").resolve()
    loaded = load_project_config(cwd=deep, env={})
    assert loaded.path == (tmp_path / "proj" / "config.yaml").resolve()


def test_invalid_run_name():
    with pytest.raises(ConfigError):
        run_config_path(Path("."), "../../etc/passwd")
