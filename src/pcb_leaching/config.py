"""Project and run configuration with explicit precedence.

Precedence (highest first): command-line override > run configuration > project/machine
configuration > environment variable > OS-specific candidate default.
"""

from __future__ import annotations

import os
import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, ValidationError, field_validator

from pcb_leaching.errors import ConfigError
from pcb_leaching.platform import candidate_defaults

PROJECT_CONFIG_NAME = "config.yaml"
RUN_CONFIG_DIR = "configs"
ENV_PROJECT_CONFIG = "PCB_LEACHING_CONFIG"
ENV_SOFTWARE = {
    "turbomole_root": "PCB_LEACHING_TURBODIR",
    "turbomole_calculate": "PCB_LEACHING_TURBOMOLE_CALCULATE",
    "cosmotherm_executable": "PCB_LEACHING_COSMOTHERM_EXECUTABLE",
    "cosmotherm_parameter_directory": "PCB_LEACHING_COSMOTHERM_PARAMETER_DIRECTORY",
    "cosmotherm_license_directory": "PCB_LEACHING_COSMOTHERM_LICENSE_DIRECTORY",
}
RUN_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$")

# Canonical calculation levels and aliases (spec Section 3.4). Candidate CTD names are unverified.
LEVEL_ALIASES: dict[str, str] = {
    "BP_SVP_AM1": "BP_SVP_AM1",
    "svp": "BP_SVP_AM1",
    "BP-SVP-AM1": "BP_SVP_AM1",
    "BP_TZVP": "BP_TZVP",
    "tzvp": "BP_TZVP",
    "BP-TZVP": "BP_TZVP",
    "BP_TZVPD_FINE": "BP_TZVPD_FINE",
    "fine": "BP_TZVPD_FINE",
    "tzvpd-fine": "BP_TZVPD_FINE",
    "BP-TZVPD-FINE": "BP_TZVPD_FINE",
    # Metal-radius sensitivity protocols (never production; see turbomole_protocols.yaml).
    "BP_TZVP_KR": "BP_TZVP_KR",
    "kr": "BP_TZVP_KR",
    "BP_TZVP_KR10": "BP_TZVP_KR10",
    "kr10": "BP_TZVP_KR10",
    "BP_TZVP_KR0": "BP_TZVP_KR0",
    "kr0": "BP_TZVP_KR0",
    # Production metal radii (amended BP_TZVP protocol, user decision 2026-12-07).
    "BP_TZVP_MR": "BP_TZVP_MR",
    "mr": "BP_TZVP_MR",
    # Radius bracket around production, on the BP_TZVP_MR geometry.
    "BP_TZVP_MR0": "BP_TZVP_MR0",
    "mr0": "BP_TZVP_MR0",
    "BP_TZVP_MR10": "BP_TZVP_MR10",
    "mr10": "BP_TZVP_MR10",
    "BP_TZVP_MRP10": "BP_TZVP_MRP10",
    "mrp10": "BP_TZVP_MRP10",
}
CANDIDATE_CTD = {
    "BP_SVP_AM1": "BP_SVP_AM1_26.ctd",
    "BP_TZVP": "BP_TZVP_26.ctd",
    "BP_TZVPD_FINE": "BP_TZVPD_FINE_26.ctd",
    "BP_TZVP_KR": "BP_TZVP_26.ctd",
    "BP_TZVP_KR10": "BP_TZVP_26.ctd",
    "BP_TZVP_KR0": "BP_TZVP_26.ctd",
    "BP_TZVP_MR": "BP_TZVP_26.ctd",
    "BP_TZVP_MR0": "BP_TZVP_26.ctd",
    "BP_TZVP_MR10": "BP_TZVP_26.ctd",
    "BP_TZVP_MRP10": "BP_TZVP_26.ctd",
}
# Levels whose files may only be used by qualification (diagnostic) COSMOtherm runs.
SENSITIVITY_LEVELS = frozenset(
    {
        "BP_TZVP_KR",
        "BP_TZVP_KR10",
        "BP_TZVP_KR0",
        "BP_TZVP_MR0",
        "BP_TZVP_MR10",
        "BP_TZVP_MRP10",
    }
)
# Levels that use another level's parameter file (reported once by the doctor).
SHARED_CTD_LEVELS = SENSITIVITY_LEVELS | {"BP_TZVP_MR"}


def canonical_level(name: str) -> str:
    try:
        return LEVEL_ALIASES[name]
    except KeyError as exc:
        raise ConfigError(
            f"Unknown calculation level {name!r}; known: {', '.join(CANDIDATE_CTD)}"
        ) from exc


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid")


class ProjectPaths(_Strict):
    library: Path = Path("library")
    data: Path = Path("data")
    runs: Path = Path("runs")


class TurbomoleConfig(_Strict):
    root: Path | None = None
    calculate: Path | None = None
    # Binary subdirectory under $TURBODIR/bin. If unset, $TURBODIR/scripts/sysname decides at
    # run time (the reference TmoleX 2026 installation used "i686-apple-darwin").
    sysname: str | None = None


class CosmothermConfig(_Strict):
    executable: Path | None = None
    parameter_directory: Path | None = None
    license_directory: Path | None = None
    # Licensed COSMObase reference files (trusted benchmarks, spec 5.5.4). If unset, the
    # DATABASE-COSMO directory next to BIN-LINUX/CTDATA-FILES is used when it exists.
    cosmobase_directory: Path | None = None


class SoftwareConfig(_Strict):
    turbomole: TurbomoleConfig = Field(default_factory=TurbomoleConfig)
    cosmotherm: CosmothermConfig = Field(default_factory=CosmothermConfig)


class LevelConfig(_Strict):
    parameterization: str
    protocol: str


class ExecutionConfig(_Strict):
    workers: int = Field(default=1, ge=1)
    cpus_per_job: int = Field(default=1, ge=1)
    progress: bool = True
    resume: bool = True
    timeout_minutes: float | None = Field(default=None, gt=0)


def _default_levels() -> dict[str, LevelConfig]:
    return {k: LevelConfig(parameterization=v, protocol=k) for k, v in CANDIDATE_CTD.items()}


class ProjectConfig(_Strict):
    project: ProjectPaths = Field(default_factory=ProjectPaths)
    software: SoftwareConfig = Field(default_factory=SoftwareConfig)
    levels: dict[str, LevelConfig] = Field(default_factory=_default_levels)
    execution: ExecutionConfig = Field(default_factory=ExecutionConfig)

    @field_validator("levels")
    @classmethod
    def _canonical_levels(cls, value: dict[str, LevelConfig]) -> dict[str, LevelConfig]:
        for key in value:
            if LEVEL_ALIASES.get(key) != key:
                raise ValueError(f"level keys must be canonical identifiers, got {key!r}")
        return value


ModeName = Literal[
    "affinity",
    "idac",
    "salt",
    "transfer",
    "activity",
    "sigma_profile",
    "sigma_potential",
    "mixing",
    "reaction",
    "redox",
]


class SolventSelection(_Strict):
    source: Literal["builtin"] = "builtin"
    formulations: list[str] | None = None
    include_generated_variants: bool = False
    scenarios: dict[str, str] = Field(default_factory=dict)


class SpeciesSelection(_Strict):
    collections: list[str] = Field(default_factory=list)
    ids: list[str] = Field(default_factory=list)


class CompositionStudy(_Strict):
    dry: bool = False
    hydrated: bool = False
    hydrogen_peroxide: bool = False


class ReportOptions(_Strict):
    csv: bool = True
    excel: bool = False
    figures: bool = False


class RunExecution(_Strict):
    workers: int | None = Field(default=None, ge=1)
    cpus_per_job: int | None = Field(default=None, ge=1)
    progress: bool | None = None
    resume: bool | None = None
    timeout_minutes: float | None = Field(default=None, gt=0)


class RunConfig(_Strict):
    name: str
    description: str = ""
    levels: list[str]
    solvents: SolventSelection = Field(default_factory=SolventSelection)
    species: SpeciesSelection = Field(default_factory=SpeciesSelection)
    modes: dict[ModeName, bool] = Field(default_factory=dict)
    references: list[str] = Field(default_factory=list)
    composition_study: CompositionStudy = Field(default_factory=CompositionStudy)
    allow_provisional_compositions: bool = False
    # "qualification": native COSMOtherm jobs may use unverified library files; all results are
    # diagnostic and kept out of production datasets (spec 5.5.5). "production": every file
    # must be validated for the exact CTD and property mode.
    purpose: Literal["production", "qualification"] = "production"
    # Milestone 5, item 3: species ID -> directory (absolute, or relative to the project root)
    # whose <species>_c<k>.cosmo files replace the library file as one native COSMOtherm
    # conformer block. Allowed in a qualification run only: the conformer files are not
    # qualified, so every result stays diagnostic. Single-level runs only.
    conformer_sets: dict[str, str] = Field(default_factory=dict)
    software: SoftwareConfig | None = None
    execution: RunExecution = Field(default_factory=RunExecution)
    reports: ReportOptions = Field(default_factory=ReportOptions)

    @field_validator("name")
    @classmethod
    def _valid_name(cls, value: str) -> str:
        if not RUN_NAME.match(value):
            raise ValueError("run name must match [A-Za-z0-9][A-Za-z0-9_.-]{0,63}")
        return value

    @field_validator("levels")
    @classmethod
    def _levels(cls, value: list[str]) -> list[str]:
        canon = [canonical_level(v) for v in value]
        if not canon:
            raise ValueError("at least one level is required")
        if len(set(canon)) != len(canon):
            raise ValueError("duplicate levels")
        return canon

    @field_validator("modes")
    @classmethod
    def _deferred_modes(cls, value: dict[str, bool]) -> dict[str, bool]:
        if value.get("redox"):
            raise ValueError("redox mode is deferred (spec Section 9.9) and cannot be enabled")
        return value


# --- loading ---------------------------------------------------------------------------------


def _read_yaml(path: Path) -> dict:
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise ConfigError(f"Cannot read {path}: {exc}") from exc
    except yaml.YAMLError as exc:
        raise ConfigError(f"Invalid YAML in {path}: {exc}") from exc
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ConfigError(f"{path}: top level must be a mapping")
    return data


def _resolve_relative(base: Path, value: Path | None) -> Path | None:
    if value is None:
        return None
    value = Path(os.path.expanduser(value))
    return value if value.is_absolute() else (base / value).resolve()


def _anchor_software(sw: SoftwareConfig, base: Path) -> SoftwareConfig:
    t, c = sw.turbomole, sw.cosmotherm
    return SoftwareConfig(
        turbomole=TurbomoleConfig(
            root=_resolve_relative(base, t.root),
            calculate=_resolve_relative(base, t.calculate),
            sysname=t.sysname,
        ),
        cosmotherm=CosmothermConfig(
            executable=_resolve_relative(base, c.executable),
            parameter_directory=_resolve_relative(base, c.parameter_directory),
            license_directory=_resolve_relative(base, c.license_directory),
            cosmobase_directory=_resolve_relative(base, c.cosmobase_directory),
        ),
    )


@dataclass(frozen=True)
class LoadedProjectConfig:
    config: ProjectConfig
    path: Path | None  # None when no file was found (built-in defaults)
    root: Path

    def project_path(self, name: Literal["library", "data", "runs"]) -> Path:
        value = getattr(self.config.project, name)
        return value if value.is_absolute() else (self.root / value)


def find_project_root(start: Path) -> Path:
    """Nearest ancestor with a project config, else with pyproject.toml, else ``start``."""
    start = start.resolve()
    chain = [start, *start.parents]
    for marker in (PROJECT_CONFIG_NAME, "pyproject.toml"):
        for directory in chain:
            if (directory / marker).is_file():
                return directory
    return start


def load_project_config(
    *,
    config_path: Path | None = None,
    project_root: Path | None = None,
    env: Mapping[str, str] | None = None,
    cwd: Path | None = None,
) -> LoadedProjectConfig:
    env = os.environ if env is None else env
    cwd = Path.cwd() if cwd is None else cwd
    if config_path is None and env.get(ENV_PROJECT_CONFIG):
        config_path = Path(env[ENV_PROJECT_CONFIG])
    if project_root is not None:
        root = project_root.resolve()
        if not root.is_dir():
            raise ConfigError(f"Project root does not exist: {root}")
    elif config_path is not None:
        root = config_path.resolve().parent
    else:
        root = find_project_root(cwd)
    if config_path is None and (root / PROJECT_CONFIG_NAME).is_file():
        config_path = root / PROJECT_CONFIG_NAME
    if config_path is None:
        return LoadedProjectConfig(ProjectConfig(), None, root)
    config_path = config_path.resolve()
    if not config_path.is_file():
        raise ConfigError(f"Project configuration not found: {config_path}")
    try:
        cfg = ProjectConfig.model_validate(_read_yaml(config_path))
    except ValidationError as exc:
        raise ConfigError(f"Invalid project configuration {config_path}:\n{exc}") from exc
    cfg = cfg.model_copy(update={"software": _anchor_software(cfg.software, config_path.parent)})
    return LoadedProjectConfig(cfg, config_path, root)


def run_config_path(root: Path, run: str) -> Path:
    candidate = Path(run)
    if candidate.suffix in (".yaml", ".yml"):
        return candidate if candidate.is_absolute() else (root / candidate)
    if not RUN_NAME.match(run):
        raise ConfigError(f"Invalid run name {run!r}")
    return root / RUN_CONFIG_DIR / f"{run}.yaml"


def load_run_config(path: Path) -> RunConfig:
    if not path.is_file():
        raise ConfigError(f"Run configuration not found: {path}")
    try:
        run = RunConfig.model_validate(_read_yaml(path))
    except ValidationError as exc:
        raise ConfigError(f"Invalid run configuration {path}:\n{exc}") from exc
    if run.software is not None:
        run = run.model_copy(update={"software": _anchor_software(run.software, path.parent)})
    return run


# --- software path resolution ----------------------------------------------------------------


@dataclass(frozen=True)
class ResolvedValue:
    value: Path | None
    source: str  # "override", "run", "project", "env:<NAME>", "default", "unset"


def _get(sw: SoftwareConfig | None, key: str) -> Path | None:
    if sw is None:
        return None
    group, _, field = key.partition("_")
    if group == "turbomole":
        return getattr(sw.turbomole, field)
    return getattr(sw.cosmotherm, field)


def resolve_software(
    project: ProjectConfig,
    *,
    run: RunConfig | None = None,
    overrides: Mapping[str, Path | None] | None = None,
    env: Mapping[str, str] | None = None,
    system: str,
) -> dict[str, ResolvedValue]:
    env = os.environ if env is None else env
    overrides = overrides or {}
    unknown = set(overrides) - set(ENV_SOFTWARE)
    if unknown:
        raise ConfigError(f"Unknown software override(s): {sorted(unknown)}")
    defaults = candidate_defaults(system)
    resolved: dict[str, ResolvedValue] = {}
    for key, env_name in ENV_SOFTWARE.items():
        if overrides.get(key) is not None:
            resolved[key] = ResolvedValue(Path(overrides[key]).expanduser().resolve(), "override")
        elif _get(run.software if run else None, key) is not None:
            resolved[key] = ResolvedValue(_get(run.software, key), "run")
        elif _get(project.software, key) is not None:
            resolved[key] = ResolvedValue(_get(project.software, key), "project")
        elif env.get(env_name):
            resolved[key] = ResolvedValue(Path(env[env_name]).expanduser(), f"env:{env_name}")
        elif getattr(defaults, key) is not None:
            resolved[key] = ResolvedValue(getattr(defaults, key), "default")
        else:
            resolved[key] = ResolvedValue(None, "unset")
    return resolved
