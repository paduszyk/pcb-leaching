"""Semantic comparison of generated inputs with harvested native reference inputs (5.5.2).

For every harvested reference job that ran one of the registered stages, the backend builds
its own ``control`` for the same elements, charge and electronic state and compares it with
the native file group by group. Only the documented additions (explicit occupation) may
differ. This qualifies the input generator; it does not qualify COSMOtherm compatibility.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field

from pcb_leaching.turbomole.basisdata import EvidenceStore
from pcb_leaching.turbomole.inputs import InputBlocked, build_stage_input, compare_controls
from pcb_leaching.turbomole.protocols import LoadedRegistry

# Harvested stage keys (see JobEvidence.stage_key) -> registered (protocol, stage).
STAGE_MAP = {
    "cosmo:def-TZVP": ("BP_TZVP", "tzvp_cosmo"),
    "fine:def2-TZVPD": ("BP_TZVPD_FINE", "fine_sp"),
    "cosmo:def-SVP": ("BP_SVP_AM1", "svp_sp"),
}


@dataclass
class ReferenceComparison:
    evidence: str
    job: str
    stage: str
    elements: list[str]
    charge: int
    multiplicity: int | None
    status: str  # "match", "declared_only", "different", "blocked", "skipped"
    differences: list[dict] = field(default_factory=list)
    note: str = ""


def verify_inputs(store: EvidenceStore, registry: LoadedRegistry) -> list[ReferenceComparison]:
    out: list[ReferenceComparison] = []
    common = registry.registry.common
    for name in store.names:
        data = json.loads((store.root / name / "evidence.json").read_text(encoding="utf-8"))
        for job in data.get("jobs", []):
            if job.get("role") != "job":
                continue
            key = job.get("stage_key")
            charge = round(job["charge"]) if job.get("charge") is not None else 0
            rc = ReferenceComparison(
                name, job["path"], key, job["elements"], charge, None, "skipped"
            )
            if key not in STAGE_MAP:
                rc.note = "not a comparable registered stage (AM1/turpac or a non-protocol basis)"
                out.append(rc)
                continue
            if not job["elements"]:
                rc.note = "reference coord missing"
                out.append(rc)
                continue
            occ = job.get("occupation", {})
            if occ.get("scheme") == "closed":
                mult = 1
            elif occ.get("scheme") == "uhf" and occ.get("alpha") is not None:
                mult = occ["alpha"] - (occ.get("beta") or 0) + 1
            else:
                rc.note = "no post-run occupation (the reference job failed)"
                out.append(rc)
                continue
            rc.multiplicity = mult
            ref_path = store.root / "controls" / f"{job['file_hashes'].get('control', '')}.txt"
            if not ref_path.is_file():
                rc.note = "reference control not stored"
                out.append(rc)
                continue
            level, stage_id = STAGE_MAP[key]
            rs = registry.resolve(level, stage_id)
            try:
                si = build_stage_input(
                    stage=rs,
                    common=common,
                    store=store,
                    title=job.get("title") or "reference",
                    atoms=None,
                    elements=job["elements"],
                    charge=charge,
                    multiplicity=mult,
                    monatomic=len(job["elements"]) == 1,
                )
            except InputBlocked as exc:
                rc.status, rc.note = "blocked", str(exc)
                out.append(rc)
                continue
            diffs = compare_controls(si.control, ref_path.read_text(encoding="utf-8"))
            rc.stage = rs.key
            rc.differences = [
                {
                    "group": d.group,
                    "generated": d.generated,
                    "reference": d.reference,
                    "declared": d.declared,
                }
                for d in diffs
            ]
            if not diffs:
                rc.status = "match"
            elif all(d.declared for d in diffs):
                rc.status = "declared_only"
            else:
                rc.status = "different"
            out.append(rc)
    return out
