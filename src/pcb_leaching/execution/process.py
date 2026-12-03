"""Run native programs as argument vectors, with files for output and bounded time.

No shell is used. Each command runs in its own process group (POSIX) or new process group
(Windows), so a timeout or interruption stops the program and its children without touching
unrelated processes.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import threading
import time
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

_ACTIVE: set[subprocess.Popen] = set()
_LOCK = threading.Lock()
_STOPPING = threading.Event()


def terminate_all() -> None:
    """Stop every program started by this coordinator (used on Ctrl-C in the main thread)."""
    _STOPPING.set()
    with _LOCK:
        procs = list(_ACTIVE)
    for p in procs:
        _kill_group(p)


@dataclass(frozen=True)
class CommandResult:
    argv: list[str]
    return_code: int | None  # None when killed after a timeout or interruption
    elapsed_s: float
    timed_out: bool
    interrupted: bool


def _kill_group(proc: subprocess.Popen) -> None:
    if proc.poll() is not None:
        return
    try:
        if sys.platform == "win32":
            proc.send_signal(signal.CTRL_BREAK_EVENT)  # type: ignore[attr-defined]
        else:
            os.killpg(proc.pid, signal.SIGTERM)
        proc.wait(timeout=10)
    except (ProcessLookupError, subprocess.TimeoutExpired, OSError):
        try:
            if sys.platform == "win32":
                proc.kill()
            else:
                os.killpg(proc.pid, signal.SIGKILL)
        except (ProcessLookupError, OSError):
            pass
        proc.wait()


def run_command(
    argv: list[str],
    *,
    cwd: Path,
    env: Mapping[str, str],
    stdout_path: Path,
    stderr_path: Path,
    timeout_s: float | None,
) -> CommandResult:
    kwargs: dict = {}
    if sys.platform == "win32":
        kwargs["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP  # type: ignore[attr-defined]
    else:
        kwargs["start_new_session"] = True
    start = time.monotonic()
    if _STOPPING.is_set():
        return CommandResult(argv, None, 0.0, False, True)
    with stdout_path.open("ab") as out, stderr_path.open("ab") as err:
        proc = subprocess.Popen(
            argv,
            cwd=cwd,
            env=dict(env),
            stdin=subprocess.DEVNULL,
            stdout=out,
            stderr=err,
            **kwargs,
        )
        with _LOCK:
            _ACTIVE.add(proc)
        try:
            rc = proc.wait(timeout=timeout_s)
            interrupted = _STOPPING.is_set() and rc != 0
            return CommandResult(
                argv, None if interrupted else rc, time.monotonic() - start, False, interrupted
            )
        except subprocess.TimeoutExpired:
            _kill_group(proc)
            return CommandResult(argv, None, time.monotonic() - start, True, False)
        except KeyboardInterrupt:
            _kill_group(proc)
            return CommandResult(argv, None, time.monotonic() - start, False, True)
        finally:
            with _LOCK:
                _ACTIVE.discard(proc)


def reset_stop_flag() -> None:
    _STOPPING.clear()
