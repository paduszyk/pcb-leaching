"""Persistent job manifest (SQLite) shared by the native backends (spec Section 10).

One coordinator process writes the manifest; workers never touch it. Every status change is
a transaction, and a human-readable CSV export is written next to the database.
"""

from __future__ import annotations

import csv
import json
import os
import sqlite3
from collections.abc import Iterable
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

STATUSES = (
    "planned",
    "ready",
    "blocked",
    "running",
    "completed",
    "failed",
    "interrupted",
    "invalid_output",
    "outdated",
)
TERMINAL_OK = "completed"

_SCHEMA = """
CREATE TABLE IF NOT EXISTS jobs (
    job_id TEXT PRIMARY KEY,
    backend TEXT NOT NULL,
    kind TEXT NOT NULL,
    species_id TEXT,
    candidate_id TEXT,
    stage TEXT,
    levels TEXT NOT NULL DEFAULT '[]',
    depends_on TEXT NOT NULL DEFAULT '[]',
    fingerprint TEXT NOT NULL,
    status TEXT NOT NULL,
    reason TEXT NOT NULL DEFAULT '',
    attempts INTEGER NOT NULL DEFAULT 0,
    workdir TEXT NOT NULL,
    result TEXT NOT NULL DEFAULT '{}',
    created TEXT NOT NULL,
    updated TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS attempts (
    job_id TEXT NOT NULL,
    attempt INTEGER NOT NULL,
    started TEXT NOT NULL,
    finished TEXT,
    elapsed_s REAL,
    return_codes TEXT NOT NULL DEFAULT '[]',
    status TEXT NOT NULL,
    reason TEXT NOT NULL DEFAULT '',
    PRIMARY KEY (job_id, attempt)
);
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
"""


def now() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")


@dataclass
class JobRow:
    job_id: str
    backend: str
    kind: str
    species_id: str | None
    candidate_id: str | None
    stage: str | None
    levels: list[str]
    depends_on: list[str]
    fingerprint: str
    status: str
    reason: str
    attempts: int
    workdir: str
    result: dict


class Manifest:
    def __init__(self, path: Path):
        self.path = path
        path.parent.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(path, isolation_level=None)
        self.db.execute("PRAGMA journal_mode=DELETE")
        self.db.executescript(_SCHEMA)

    def close(self) -> None:
        self.db.close()

    def __enter__(self) -> Manifest:
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    # --- reads ---------------------------------------------------------------------------

    def _row(self, r: tuple) -> JobRow:
        return JobRow(
            job_id=r[0],
            backend=r[1],
            kind=r[2],
            species_id=r[3],
            candidate_id=r[4],
            stage=r[5],
            levels=json.loads(r[6]),
            depends_on=json.loads(r[7]),
            fingerprint=r[8],
            status=r[9],
            reason=r[10],
            attempts=r[11],
            workdir=r[12],
            result=json.loads(r[13]),
        )

    _COLS = (
        "job_id, backend, kind, species_id, candidate_id, stage, levels, depends_on, "
        "fingerprint, status, reason, attempts, workdir, result"
    )

    def get(self, job_id: str) -> JobRow | None:
        r = self.db.execute(f"SELECT {self._COLS} FROM jobs WHERE job_id=?", (job_id,)).fetchone()
        return self._row(r) if r else None

    def jobs(self, backend: str | None = None) -> list[JobRow]:
        q = f"SELECT {self._COLS} FROM jobs"
        args: tuple = ()
        if backend:
            q += " WHERE backend=?"
            args = (backend,)
        return [self._row(r) for r in self.db.execute(q + " ORDER BY job_id", args)]

    def counts(self, backend: str | None = None) -> dict[str, int]:
        out: dict[str, int] = {}
        for j in self.jobs(backend):
            out[j.status] = out.get(j.status, 0) + 1
        return out

    # --- writes --------------------------------------------------------------------------

    def upsert_planned(
        self,
        *,
        job_id: str,
        backend: str,
        kind: str,
        species_id: str | None,
        candidate_id: str | None,
        stage: str | None,
        levels: Iterable[str],
        depends_on: Iterable[str],
        fingerprint: str,
        status: str,
        reason: str,
        workdir: str,
    ) -> str:
        """Insert or refresh a planned job. Returns the resulting status.

        A completed job whose fingerprint changed becomes ``outdated`` and is planned again;
        its attempts are kept. A job with an unchanged fingerprint keeps its status.
        """
        assert status in ("planned", "ready", "blocked")
        existing = self.get(job_id)
        ts = now()
        if existing is None:
            self.db.execute(
                "INSERT INTO jobs (job_id, backend, kind, species_id, candidate_id, stage, levels,"
                " depends_on, fingerprint, status, reason, workdir, created, updated)"
                " VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (
                    job_id,
                    backend,
                    kind,
                    species_id,
                    candidate_id,
                    stage,
                    json.dumps(sorted(set(levels))),
                    json.dumps(list(depends_on)),
                    fingerprint,
                    status,
                    reason,
                    workdir,
                    ts,
                    ts,
                ),
            )
            return status
        new_status = existing.status
        new_reason = existing.reason
        if existing.fingerprint != fingerprint:
            new_status, new_reason = status, reason
            if existing.status == TERMINAL_OK:
                new_reason = (reason + "; " if reason else "") + "inputs changed since completion"
        elif existing.status in ("planned", "ready", "blocked"):
            new_status, new_reason = status, reason
        levels_all = sorted(set(existing.levels) | set(levels))
        self.db.execute(
            "UPDATE jobs SET kind=?, species_id=?, candidate_id=?, stage=?, levels=?,"
            " depends_on=?, fingerprint=?, status=?, reason=?, workdir=?, updated=? WHERE job_id=?",
            (
                kind,
                species_id,
                candidate_id,
                stage,
                json.dumps(levels_all),
                json.dumps(list(depends_on)),
                fingerprint,
                new_status,
                new_reason,
                workdir,
                ts,
                job_id,
            ),
        )
        if existing.fingerprint != fingerprint and existing.status == TERMINAL_OK:
            # Keep the old result for audit under "superseded".
            res = dict(existing.result)
            res = {"superseded": res}
            self.db.execute("UPDATE jobs SET result=? WHERE job_id=?", (json.dumps(res), job_id))
        return new_status

    def set_status(self, job_id: str, status: str, reason: str = "", result: dict | None = None):
        assert status in STATUSES
        if result is None:
            self.db.execute(
                "UPDATE jobs SET status=?, reason=?, updated=? WHERE job_id=?",
                (status, reason, now(), job_id),
            )
        else:
            self.db.execute(
                "UPDATE jobs SET status=?, reason=?, result=?, updated=? WHERE job_id=?",
                (status, reason, json.dumps(result), now(), job_id),
            )

    def start_attempt(self, job_id: str) -> int:
        self.db.execute("BEGIN IMMEDIATE")
        try:
            row = self.get(job_id)
            if row is None:
                raise KeyError(job_id)
            if row.status == "running":
                raise RuntimeError(f"job {job_id} is already running")
            n = row.attempts + 1
            self.db.execute(
                "UPDATE jobs SET status='running', reason='', attempts=?, updated=? WHERE job_id=?",
                (n, now(), job_id),
            )
            self.db.execute(
                "INSERT INTO attempts (job_id, attempt, started, status) VALUES (?,?,?,?)",
                (job_id, n, now(), "running"),
            )
            self.db.execute("COMMIT")
        except Exception:
            self.db.execute("ROLLBACK")
            raise
        return n

    def finish_attempt(
        self,
        job_id: str,
        attempt: int,
        *,
        status: str,
        reason: str,
        elapsed_s: float,
        return_codes: list[int | None],
        result: dict,
    ) -> None:
        self.db.execute("BEGIN IMMEDIATE")
        try:
            self.db.execute(
                "UPDATE attempts SET finished=?, elapsed_s=?, return_codes=?, status=?, reason=?"
                " WHERE job_id=? AND attempt=?",
                (now(), elapsed_s, json.dumps(return_codes), status, reason, job_id, attempt),
            )
            self.db.execute(
                "UPDATE jobs SET status=?, reason=?, result=?, updated=? WHERE job_id=?",
                (status, reason, json.dumps(result), now(), job_id),
            )
            self.db.execute("COMMIT")
        except Exception:
            self.db.execute("ROLLBACK")
            raise

    def recover_stale(self) -> list[str]:
        """Mark jobs left 'running' by a previous, terminated coordinator as interrupted."""
        stale = [j.job_id for j in self.jobs() if j.status == "running"]
        for jid in stale:
            self.db.execute(
                "UPDATE attempts SET status='interrupted', reason='coordinator stopped',"
                " finished=? WHERE job_id=? AND status='running'",
                (now(), jid),
            )
            self.set_status(jid, "interrupted", "coordinator stopped while running")
        return stale

    def attempts(self, job_id: str) -> list[dict]:
        rows = self.db.execute(
            "SELECT attempt, started, finished, elapsed_s, return_codes, status, reason"
            " FROM attempts WHERE job_id=? ORDER BY attempt",
            (job_id,),
        ).fetchall()
        keys = ("attempt", "started", "finished", "elapsed_s", "return_codes", "status", "reason")
        return [dict(zip(keys, r, strict=True)) for r in rows]

    def export_csv(self, path: Path) -> None:
        tmp = path.with_suffix(".csv.tmp")
        with tmp.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(
                [
                    "job_id",
                    "backend",
                    "kind",
                    "species_id",
                    "candidate_id",
                    "stage",
                    "levels",
                    "status",
                    "reason",
                    "attempts",
                    "fingerprint",
                    "workdir",
                ]
            )
            for j in self.jobs():
                w.writerow(
                    [
                        j.job_id,
                        j.backend,
                        j.kind,
                        j.species_id or "",
                        j.candidate_id or "",
                        j.stage or "",
                        ";".join(j.levels),
                        j.status,
                        j.reason,
                        j.attempts,
                        j.fingerprint,
                        j.workdir,
                    ]
                )
        os.replace(tmp, path)
