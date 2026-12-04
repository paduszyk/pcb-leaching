"""Property adapters for native COSMOtherm 2026 tables.

Each layout was taken from archived native output (``tests/fixtures/cosmotherm/2026``):

* activity coefficients: ``Property  job N : Activity coefficients ln(gamma) ;`` with columns
  ``Nr Compound ln(gamma)`` (fixture gamma_s02_reported_bp_tzvp);
* salt screening: one table per salt line, ``Property  job N : Solubility of salt
  ch[2]cu2_4_cl[1] ;`` with columns ``w_solub log10(x_solub) mu(self) mu(solv) DG_fus MolWeight
  log10(S)`` (fixtures salt_*); ``mu(solv)`` equals sum(nu_i * Mu_i) of the same medium's
  simple-mixture job to the printed precision, with the shared solvent ion at its finite-x
  pseudo-chemical potential;
* sigma potentials: ``.pot`` with ``# Sigma potential (s [e/nm^2], mu(s) [kJ/mol nm^2])
  Settings: T= ... ;`` followed by 61 points (fixture affinity_s02_reported_bp_tzvp).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from pcb_leaching.cosmotherm.tabfile import TabBlock, parse_tab

_SALT_NAME = re.compile(r"([a-z0-9_]+)\[(\d+)\]")
SALT_COLUMNS = (
    "w_solub",
    "log10(x_solub)",
    "mu(self)",
    "mu(solv)",
    "DG_fus",
    "MolWeight",
    "log10(S)",
)


def _blocks(tab_path: Path, property_prefix: str) -> dict[int, TabBlock]:
    out: dict[int, TabBlock] = {}
    for b in parse_tab(tab_path).blocks:
        if not b.meta.get("property", "").startswith(property_prefix):
            continue
        if b.job_index is None or b.job_index in out:
            raise ValueError(f"{property_prefix!r} table without a unique job number")
        out[b.job_index] = b
    return out


def read_gamma(tab_path: Path, job: int) -> dict[str, float | None]:
    b = _blocks(tab_path, "Activity coefficients ln(gamma)").get(job)
    if b is None:
        raise ValueError(f"no activity-coefficient table for job {job}")
    if b.header != ["Nr", "Compound", "ln(gamma)"]:
        raise ValueError(f"unexpected activity-coefficient columns {b.header}")
    return {r[1].text: r[2].value for r in b.rows}


@dataclass(frozen=True)
class SaltResult:
    job: int
    native_name: str
    components: dict[str, int]
    values: dict[str, float | None]
    general: str


def parse_salt_name(name: str) -> dict[str, int]:
    parts = _SALT_NAME.findall(name)
    if not parts or "".join(f"{c}[{n}]" for c, n in parts) != name:
        raise ValueError(f"unexpected salt name {name!r}")
    return {c: int(n) for c, n in parts}


def read_salts(tab_path: Path) -> dict[int, SaltResult]:
    out: dict[int, SaltResult] = {}
    for job, b in _blocks(tab_path, "Solubility of salt").items():
        missing = [c for c in ("Compound", *SALT_COLUMNS) if c not in b.header]
        if missing or len(b.rows) != 1:
            raise ValueError(f"salt table job {job}: columns {b.header}, {len(b.rows)} rows")
        rec = b.records()[0]
        name = rec["Compound"].text
        out[job] = SaltResult(
            job=job,
            native_name=name,
            components=parse_salt_name(name),
            values={c: rec[c].value for c in SALT_COLUMNS},
            general=b.meta.get("general", ""),
        )
    return out


def read_pot(path: Path) -> tuple[str, list[tuple[float, float]]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    head = [ln for ln in lines if ln.startswith("#")]
    if len(head) != 1 or "Sigma potential (s [e/nm^2], mu(s) [kJ/mol nm^2])" not in head[0]:
        raise ValueError(f"unexpected .pot header(s): {head[:2]}")
    settings = head[0].split("Settings:", 1)[1].strip() if "Settings:" in head[0] else ""
    pts = []
    for ln in lines:
        if ln.startswith("#") or not ln.strip():
            continue
        f = ln.split()
        if len(f) != 2:
            raise ValueError(f"unexpected .pot line {ln!r}")
        pts.append((float(f[0]), float(f[1])))
    return settings, pts
