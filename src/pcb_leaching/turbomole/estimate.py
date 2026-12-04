"""Cost estimate for planned TURBOMOLE jobs from measured attempts of earlier runs (spec 7.2).

No timing is invented. Every planned candidate is assigned a *cost class* derived from its
species definition (monatomic; molecule by atom count; metal complex by coordination number
and ligand set). For each class, the measured wall times of earlier runs (normally the pilot
manifest) give the estimate:

* ``final``: elapsed time of the last attempt of each completed job of that class and stage;
* ``all_attempts``: the summed elapsed time of every attempt of those jobs, including failed
  and interrupted ones, which is what a run really costs when retries are needed;
* failures: jobs of the class that never completed, with their summed attempt time.

Classes without measurements are reported as such and are not filled with a guess. The
estimate is sequential CPU wall time of one job at a time; dividing by the worker count gives
a lower bound for the run's wall time only if jobs do not compete for cores or licenses.
"""

from __future__ import annotations

import sqlite3
import statistics
from dataclasses import dataclass, field
from pathlib import Path

from pcb_leaching.library.loader import Library
from pcb_leaching.library.models import Species

# Atom-count edges for molecules: small rigid (<=4 atoms), medium (5-11), flexible (>=12).
MOLECULE_EDGES = (4, 11)


def cost_class(sp: Species) -> str:
    """A coarse, definition-based class used to transfer measured timings between species."""
    n_atoms = sum(sp.elements.values())
    if sp.kind == "monatomic_ion" or n_atoms == 1:
        return "monatomic"
    if sp.kind == "molecule":
        if n_atoms <= MOLECULE_EDGES[0]:
            return f"molecule <= {MOLECULE_EDGES[0]} atoms"
        if n_atoms <= MOLECULE_EDGES[1]:
            return f"molecule {MOLECULE_EDGES[0] + 1}-{MOLECULE_EDGES[1]} atoms"
        return f"molecule >= {MOLECULE_EDGES[1] + 1} atoms"
    lig = {k for k, v in sp.ligands.items() if v}
    if lig == {"cl"}:
        kind = "Cl"
    elif lig == {"wat"}:
        kind = "H2O"
    elif lig == {"cl", "wat"}:
        kind = "Cl+H2O"
    else:
        kind = "+".join(sorted(lig)) or "other"
    return f"metal CN{sp.coordination_number} {kind}"


@dataclass
class Observation:
    job_id: str
    species_id: str
    status: str
    final_s: float | None  # last attempt of a completed job
    total_s: float  # every attempt
    attempts: int


@dataclass
class ClassEstimate:
    cost_class: str
    planned: int = 0
    planned_species: set[str] = field(default_factory=set)
    observations: list[Observation] = field(default_factory=list)
    atoms: list[int] = field(default_factory=list)  # atom counts of planned and pilot species
    proxy: str | None = None  # measured class used for an unmeasured one (nearest atom count)

    @property
    def family(self) -> str:
        return self.cost_class.split()[0]

    @property
    def mean_atoms(self) -> float:
        return statistics.fmean(self.atoms) if self.atoms else 0.0

    @property
    def completed(self) -> list[Observation]:
        return [o for o in self.observations if o.status == "completed" and o.final_s]

    @property
    def failed(self) -> list[Observation]:
        return [o for o in self.observations if o.status != "completed"]

    def stats(self) -> dict | None:
        done = self.completed
        if not done:
            return None
        finals = sorted(o.final_s for o in done)  # type: ignore[misc]
        totals = sorted(o.total_s for o in done)
        n_all = len(self.observations)
        return {
            "n": len(done),
            "min_s": finals[0],
            "median_s": statistics.median(finals),
            "max_s": finals[-1],
            "median_all_attempts_s": statistics.median(totals),
            "failure_rate": (n_all - len(done)) / n_all if n_all else 0.0,
        }

    def to_dict(self) -> dict:
        s = self.stats()
        out = {
            "cost_class": self.cost_class,
            "planned_candidates": self.planned,
            "planned_species": sorted(self.planned_species),
            "pilot_jobs": len(self.observations),
            "pilot_completed": len(self.completed),
            "pilot_failed": len(self.failed),
            "pilot_failed_time_s": sum(o.total_s for o in self.failed),
            "pilot_species": sorted({o.species_id for o in self.observations}),
            "stats": s,
            "proxy_class": self.proxy,
        }
        if s:
            out["estimate_median_s"] = self.planned * s["median_s"]
            out["estimate_max_s"] = self.planned * s["max_s"]
            out["estimate_all_attempts_s"] = self.planned * s["median_all_attempts_s"]
        return out


def load_observations(manifest_path: Path, stage_key: str) -> list[Observation]:
    """Measured attempts for one stage from a run manifest (read only)."""
    if not manifest_path.is_file():
        return []
    con = sqlite3.connect(f"file:{manifest_path}?mode=ro", uri=True)
    try:
        jobs = con.execute(
            "SELECT job_id, species_id, status FROM jobs WHERE backend = 'turbomole' AND kind = ?",
            (stage_key,),
        ).fetchall()
        out: list[Observation] = []
        for job_id, sid, status in jobs:
            atts = con.execute(
                "SELECT attempt, status, elapsed_s FROM attempts WHERE job_id = ? ORDER BY attempt",
                (job_id,),
            ).fetchall()
            if not atts:
                continue
            total = sum(a[2] or 0.0 for a in atts)
            last = atts[-1]
            final = last[2] if status == "completed" and last[1] == "completed" else None
            out.append(Observation(job_id, sid, status, final, total, len(atts)))
        return out
    finally:
        con.close()


@dataclass
class CostEstimate:
    stage: str
    source: str
    classes: dict[str, ClassEstimate]
    already_completed: list[str]  # (species, candidate) completed in the source run

    def assign_proxies(self) -> None:
        """Give each unmeasured class without pilot failures the measured class of the same
        family (metal/molecule/monatomic) with the nearest mean atom count. Classes whose pilot
        jobs all failed get no proxy: their cost is unknown and the failure is the finding."""
        measured = [c for c in self.classes.values() if c.stats()]
        for c in self.classes.values():
            c.proxy = None
            if not c.planned or c.stats() or c.failed:
                continue
            same = [m for m in measured if m.family == c.family]
            if same:
                c.proxy = min(
                    same, key=lambda m: (abs(m.mean_atoms - c.mean_atoms), m.cost_class)
                ).cost_class

    def totals(self) -> dict:
        known = [c for c in self.classes.values() if c.planned and c.stats()]
        unknown = [c for c in self.classes.values() if c.planned and not c.stats()]
        proxied = [c for c in unknown if c.proxy]
        no_estimate = [c for c in unknown if not c.proxy]

        def by_proxy(key: str) -> float:
            return sum(c.planned * self.classes[c.proxy].stats()[key] for c in proxied)

        return {
            "proxy_candidates": sum(c.planned for c in proxied),
            "proxy_median_s": by_proxy("median_s"),
            "proxy_max_s": by_proxy("max_s"),
            "no_estimate_candidates": sum(c.planned for c in no_estimate),
            "no_estimate_classes": sorted(c.cost_class for c in no_estimate),
            "planned_candidates": sum(c.planned for c in self.classes.values()),
            "estimated_candidates": sum(c.planned for c in known),
            "unmeasured_candidates": sum(c.planned for c in unknown),
            "unmeasured_classes": sorted(c.cost_class for c in unknown),
            "median_s": sum(c.to_dict()["estimate_median_s"] for c in known),
            "max_s": sum(c.to_dict()["estimate_max_s"] for c in known),
            "all_attempts_s": sum(c.to_dict()["estimate_all_attempts_s"] for c in known),
            "classes_with_pilot_failures": sorted(
                c.cost_class for c in self.classes.values() if c.planned and c.failed
            ),
        }

    def to_dict(self) -> dict:
        return {
            "stage": self.stage,
            "source": self.source,
            "basis": "measured elapsed times of the source run; no extrapolation by theory",
            "already_completed_in_source": self.already_completed,
            "totals": self.totals(),
            "classes": [c.to_dict() for c in sorted(self.classes.values(), key=_order)],
        }


def _order(c: ClassEstimate) -> tuple:
    return (-c.planned, c.cost_class)


def estimate(
    lib: Library,
    planned: list[tuple[str, str]],
    stage_key: str,
    manifest_path: Path | list[Path],
) -> CostEstimate:
    """Estimate ``planned`` (species, candidate) pairs of one stage from measured manifests.

    Several manifests (e.g. two pilots) are pooled; each job of each run is one observation.
    """
    paths = manifest_path if isinstance(manifest_path, list) else [manifest_path]
    obs = [o for p in paths for o in load_observations(p, stage_key)]
    classes: dict[str, ClassEstimate] = {}
    for o in obs:
        sp = lib.species.get(o.species_id)
        if sp is None:
            continue
        key = cost_class(sp)
        c = classes.setdefault(key, ClassEstimate(key))
        c.observations.append(o)
        c.atoms.append(sum(sp.elements.values()))
    for sid, _cand in planned:
        sp = lib.species[sid]
        key = cost_class(sp)
        c = classes.setdefault(key, ClassEstimate(key))
        c.planned += 1
        c.planned_species.add(sid)
        c.atoms.append(sum(sp.elements.values()))
    done = {tuple(o.job_id.split("__", 2)[:2]) for o in obs if o.status == "completed"}
    already = sorted(f"{s}/{c}" for s, c in planned if (s, c) in done)
    est = CostEstimate(stage_key, ", ".join(str(p) for p in paths), classes, already)
    est.assign_proxies()
    return est


def format_duration(seconds: float) -> str:
    if seconds < 90:
        return f"{seconds:.0f} s"
    if seconds < 5400:
        return f"{seconds / 60:.1f} min"
    return f"{seconds / 3600:.1f} h"
