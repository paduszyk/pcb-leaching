"""Native TURBOMOLE process environment.

Mirrors what the vendor scripts do (``check_TM_installation.sh`` in the TmoleX 2026 user
directory): ``$TURBODIR/scripts`` and ``$TURBODIR/bin/<sysname>`` first on PATH, and
``PARA_ARCH``/``PARNODES`` unset for serial runs. The reference build reports "Program not
compiled with OMP parallelization", so one CPU per job is the only supported setting.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from pcb_leaching.errors import PcbLeachingError


class EnvironmentError_(PcbLeachingError):
    """TURBOMOLE cannot be located or configured for execution."""


@dataclass(frozen=True)
class TurbomoleEnvironment:
    turbodir: Path
    sysname: str
    env: dict[str, str]
    executables: dict[str, Path]
    sysname_source: str = ""

    def argv(self, command: list[str]) -> list[str]:
        exe = self.executables.get(command[0])
        if exe is None:
            raise EnvironmentError_(f"TURBOMOLE program {command[0]!r} was not found")
        return [str(exe), *command[1:]]


def _run_sysname(turbodir: Path) -> tuple[str | None, str]:
    """Ask ``$TURBODIR/scripts/sysname``. Returns (name or None, diagnostic text)."""
    script = turbodir / "scripts" / "sysname"
    if not script.is_file():
        return None, f"{script} not found"
    env = {**os.environ, "TURBODIR": str(turbodir)}
    env.pop("TURBOMOLE_SYSNAME", None)
    try:
        out = subprocess.run([str(script)], env=env, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError) as exc:
        return None, f"could not run {script}: {exc}"
    detail = (out.stderr or out.stdout).strip().splitlines()
    if out.returncode != 0:
        msg = f"{script} exited with status {out.returncode}"
        return None, msg + (f" ({detail[-1]})" if detail else "")
    name = out.stdout.strip().split()[0] if out.stdout.strip() else ""
    return (name or None), ("" if name else f"{script} printed no system name")


PARALLEL_SUFFIXES = ("_smp", "_mpi", "_ga")


def _binary_dirs(turbodir: Path) -> list[str]:
    """Subdirectories of $TURBODIR/bin that contain ridft."""
    bindir = turbodir / "bin"
    if not bindir.is_dir():
        return []
    return sorted(p.name for p in bindir.iterdir() if (p / "ridft").is_file())


def resolve_sysname(turbodir: Path, configured: str | None) -> tuple[str, str]:
    """Binary subdirectory and where it came from.

    Order: configuration/CLI > TURBOMOLE_SYSNAME in the environment > sysname script > the
    only bin/ subdirectory that contains ridft. On the reference Mac the sysname script exits
    with status 1 when run outside TmoleX, while TmoleX ran modules from
    bin/i686-apple-darwin, so the last fallback is needed there.
    """
    if configured:
        return configured, "configuration"
    if os.environ.get("TURBOMOLE_SYSNAME"):
        return os.environ["TURBOMOLE_SYSNAME"], "environment TURBOMOLE_SYSNAME"
    name, diagnostic = _run_sysname(turbodir)
    if name:
        return name, "sysname script"
    candidates = _binary_dirs(turbodir)
    # Parallel builds carry a suffix (e.g. "_smp", "_mpi"); runs here are serial
    # (PARA_ARCH unset), as in the reference TmoleX jobs (bin/i686-apple-darwin).
    serial = [c for c in candidates if not c.endswith(PARALLEL_SUFFIXES)]
    if len(serial) == 1:
        return serial[0], f"only serial bin/ directory with ridft ({diagnostic})"
    raise EnvironmentError_(
        f"{diagnostic}; serial bin/ directories with ridft: {serial or 'none'}. "
        "Set software.turbomole.sysname in config.yaml (or --sysname)."
    )


def resolve_environment(
    turbodir: Path | None,
    *,
    sysname: str | None,
    programs: tuple[str, ...] = ("jobex", "ridft"),
    base_env: Mapping[str, str] | None = None,
) -> TurbomoleEnvironment:
    if turbodir is None:
        raise EnvironmentError_("TURBOMOLE root is not configured (software.turbomole.root)")
    turbodir = Path(turbodir)
    if not turbodir.is_dir():
        raise EnvironmentError_(f"TURBOMOLE root does not exist: {turbodir}")
    sysname, source = resolve_sysname(turbodir, sysname)
    bindir = turbodir / "bin" / sysname
    if not bindir.is_dir():
        raise EnvironmentError_(f"binary directory not found: {bindir}")
    env = dict(os.environ if base_env is None else base_env)
    for key in ("PARA_ARCH", "PARNODES"):
        env.pop(key, None)
    env["TURBODIR"] = str(turbodir)
    # Scripts such as jobex call sysname themselves; TURBOMOLE_SYSNAME makes them use the
    # same binary directory as this runner.
    env["TURBOMOLE_SYSNAME"] = sysname
    env["PATH"] = os.pathsep.join(
        [str(turbodir / "scripts"), str(bindir), env.get("PATH", "")]
    ).rstrip(os.pathsep)
    exes: dict[str, Path] = {}
    for prog in programs:
        found = shutil.which(prog, path=env["PATH"])
        if found is None:
            raise EnvironmentError_(f"{prog} not found in {turbodir / 'scripts'} or {bindir}")
        exes[prog] = Path(found)
    return TurbomoleEnvironment(turbodir, sysname, env, exes, source)
