"""Solvent rankings per metal species form and their robustness across forms (spec 13.2).

A *form* is one predefined species (species transfer) or one electroneutral salt descriptor
(salt transfer) of a metal. For every form the media are ranked by their transfer value from
the pure-water reference (lower = more favourable for that form). Rankings of different forms
of the same metal are then compared pairwise on the media that both forms have values for.

Conventions (all stated in the outputs):

* Only one level, one descriptor and one temperature per comparison. Media at different
  temperatures (e.g. S04 at 333.15 K) are never ranked together (spec 6.3).
* Values are rounded to ``tie_resolution_kj_mol`` before ranking; equal rounded values are
  ties. Ranks are average ranks (1 = most favourable).
* Spearman's rho and Kendall's tau-b (tie-corrected) on the common media. With fewer than
  ``min_media`` common media the coefficients are not computed (too few observations).
* Top-k overlap: the media whose minimum rank is <= k in each ranking (ties at the boundary
  included), compared by the Jaccard index |A ∩ B| / |A ∪ B|.
* Comparisons with fewer than ``small_sample_below`` common media are flagged as small
  samples: with three media, rho can only be -1, -0.5, 0.5 or 1.
* Rank shift: per medium, the largest minus the smallest rank across the forms of a metal.
* Verdict per metal: ``robust`` if every pair of forms has Spearman rho >= ``robust_rho`` and
  all forms agree on the most favourable medium; ``not robust`` otherwise; ``insufficient``
  if fewer than two forms or fewer than ``min_media`` common media.

A consistent ranking is a potentially robust qualitative screening descriptor; it does not
prove the dissolved speciation (spec 13.2). An inconsistent ranking means the solvent order
depends on the assumed species form and must not be reported as a metal-level result.
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from dataclasses import asdict, dataclass
from itertools import combinations

from scipy.stats import kendalltau, rankdata, spearmanr

from pcb_leaching.library.loader import Library

SPECIES_TRANSFER = "species_transfer"
SALT_TRANSFER = "salt_transfer"


@dataclass(frozen=True)
class RankingPolicy:
    tie_resolution_kj_mol: float = 0.01
    top_k: int = 1
    min_media: int = 3
    small_sample_below: int = 5
    robust_rho: float = 0.8

    def describe(self) -> str:
        return (
            f"ascending transfer value; ties within {self.tie_resolution_kj_mol} kJ/mol "
            f"(average ranks); Spearman rho and Kendall tau-b on common media (n >= "
            f"{self.min_media}; small sample below {self.small_sample_below}); "
            f"top-{self.top_k} Jaccard overlap; robust if all pairwise "
            f"rho >= {self.robust_rho} and the same most favourable medium"
        )


def _f(x) -> float | None:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def forms_from_rows(
    transfer: Iterable[dict], salt_transfer: Iterable[dict], lib: Library
) -> list[dict]:
    """Normalize transfer rows into ``(descriptor, level, T, metal, form, medium, value)``."""
    out: list[dict] = []
    for r in transfer:
        sp = lib.species.get(r["species_id"])
        v = _f(r.get("delta_tr_mu_kj_mol"))
        if sp is None or sp.metal is None or v is None:
            continue
        out.append(
            {
                "descriptor": SPECIES_TRANSFER,
                "level": r["level"],
                "temperature_k": float(r["temperature_k"]),
                "metal": sp.metal,
                "form_id": sp.id,
                "form_charge": sp.charge,
                "medium_id": r["medium_id"],
                "medium_status": r.get("medium_status", ""),
                "value_kj_mol": v,
                "scope": r.get("scope", ""),
            }
        )
    for r in salt_transfer:
        salt = lib.salts.get(r["salt_id"])
        v = _f(r.get("delta_tr_mu_salt_kj_mol"))
        if salt is None or v is None:
            continue
        sp = lib.species[salt.metal_species]
        out.append(
            {
                "descriptor": SALT_TRANSFER,
                "level": r["level"],
                "temperature_k": float(r["temperature_k"]),
                "metal": sp.metal,
                "form_id": salt.salt_id,
                "form_charge": 0,
                "medium_id": r["medium_id"],
                "medium_status": r.get("medium_status", ""),
                "value_kj_mol": v,
                "scope": r.get("scope", ""),
            }
        )
    return out


def _ranks(values: dict[str, float], tie: float) -> tuple[dict[str, float], dict[str, float]]:
    media = sorted(values)
    rounded = [round(values[m] / tie) for m in media]
    avg = rankdata(rounded, method="average")
    mins = rankdata(rounded, method="min")
    return (
        {m: float(a) for m, a in zip(media, avg, strict=True)},
        {m: float(a) for m, a in zip(media, mins, strict=True)},
    )


@dataclass
class PairComparison:
    descriptor: str
    level: str
    temperature_k: float
    metal: str
    form_a: str
    form_b: str
    n_common: int
    spearman_rho: float | None
    kendall_tau_b: float | None
    top_k: int
    top_k_jaccard: float | None
    top_a: str
    top_b: str
    max_rank_shift: float | None
    small_sample: bool
    provisional_media: bool
    scope: str


@dataclass
class MetalVerdict:
    descriptor: str
    level: str
    temperature_k: float
    metal: str
    forms: int
    media: int
    pairs: int
    min_spearman_rho: float | None
    min_kendall_tau_b: float | None
    same_best_medium: bool | None
    best_media: str
    verdict: str
    small_sample: bool
    provisional_media: bool
    scope: str
    policy: str


def _nan_none(x) -> float | None:
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else float(x)


def analyse(
    rows: list[dict], policy: RankingPolicy | None = None
) -> tuple[list[dict], list[dict], list[dict]]:
    """Return ``(rankings, pair comparisons, metal verdicts)`` as lists of dicts."""
    policy = policy or RankingPolicy()
    groups: dict[tuple, dict[str, dict[str, dict]]] = {}
    for r in rows:
        key = (r["descriptor"], r["level"], r["temperature_k"], r["metal"])
        groups.setdefault(key, {}).setdefault(r["form_id"], {})[r["medium_id"]] = r

    rankings: list[dict] = []
    pairs: list[dict] = []
    verdicts: list[dict] = []
    for key in sorted(groups):
        descriptor, level, temp, metal = key
        forms = groups[key]
        ranked: dict[str, tuple[dict[str, float], dict[str, float]]] = {}
        provisional = any(
            r["medium_status"] == "provisional" for f in forms.values() for r in f.values()
        )
        scope = (
            "diagnostic"
            if any(r["scope"] == "diagnostic" for f in forms.values() for r in f.values())
            else "production"
        )
        for form_id, media in sorted(forms.items()):
            vals = {m: r["value_kj_mol"] for m, r in media.items()}
            avg, mins = _ranks(vals, policy.tie_resolution_kj_mol)
            ranked[form_id] = (avg, mins)
            for m in sorted(vals, key=lambda m: (avg[m], m)):
                rankings.append(
                    {
                        "descriptor": descriptor,
                        "level": level,
                        "temperature_k": temp,
                        "metal": metal,
                        "form_id": form_id,
                        "form_charge": media[m]["form_charge"],
                        "medium_id": m,
                        "medium_status": media[m]["medium_status"],
                        "delta_tr_kj_mol": vals[m],
                        "rank": avg[m],
                        "n_media": len(vals),
                        "scope": media[m]["scope"],
                    }
                )
        metal_pairs: list[PairComparison] = []
        for a, b in combinations(sorted(forms), 2):
            common = sorted(set(forms[a]) & set(forms[b]))
            n = len(common)
            too_few = n < policy.min_media
            small = n < policy.small_sample_below
            # Re-rank on the common media only, so both rankings cover the same set.
            va = {m: forms[a][m]["value_kj_mol"] for m in common}
            vb = {m: forms[b][m]["value_kj_mol"] for m in common}
            rho = tau = jac = shift = None
            top_a = top_b = ""
            if n >= 2:
                ra, ma = _ranks(va, policy.tie_resolution_kj_mol)
                rb, mb = _ranks(vb, policy.tie_resolution_kj_mol)
                ta = {m for m in common if ma[m] <= policy.top_k}
                tb = {m for m in common if mb[m] <= policy.top_k}
                jac = len(ta & tb) / len(ta | tb)
                top_a, top_b = ";".join(sorted(ta)), ";".join(sorted(tb))
                shift = max(abs(ra[m] - rb[m]) for m in common)
                if not too_few:
                    xa = [ra[m] for m in common]
                    xb = [rb[m] for m in common]
                    if len(set(xa)) > 1 and len(set(xb)) > 1:
                        rho = _nan_none(spearmanr(xa, xb).statistic)
                        tau = _nan_none(kendalltau(xa, xb, variant="b").statistic)
            metal_pairs.append(
                PairComparison(
                    descriptor,
                    level,
                    temp,
                    metal,
                    a,
                    b,
                    n,
                    rho,
                    tau,
                    policy.top_k,
                    jac,
                    top_a,
                    top_b,
                    shift,
                    small,
                    provisional,
                    scope,
                )
            )
        pairs.extend(asdict(p) for p in metal_pairs)

        all_media = set().union(*(set(f) for f in forms.values()))
        best = {f: {m for m, r in ranked[f][1].items() if r <= 1} for f in ranked}
        same_best = len({frozenset(b) for b in best.values()}) == 1 if len(best) > 1 else None
        rhos = [p.spearman_rho for p in metal_pairs]
        taus = [p.kendall_tau_b for p in metal_pairs]
        if len(forms) < 2 or not metal_pairs or any(r is None for r in rhos):
            verdict = "insufficient"
        elif min(rhos) >= policy.robust_rho and same_best:  # type: ignore[type-var]
            verdict = "robust"
        else:
            verdict = "not robust"
        verdicts.append(
            asdict(
                MetalVerdict(
                    descriptor,
                    level,
                    temp,
                    metal,
                    len(forms),
                    len(all_media),
                    len(metal_pairs),
                    min((r for r in rhos if r is not None), default=None),
                    min((t for t in taus if t is not None), default=None),
                    same_best,
                    "; ".join(f"{f}: {','.join(sorted(b))}" for f, b in sorted(best.items())),
                    verdict,
                    any(p.small_sample for p in metal_pairs),
                    provisional,
                    scope,
                    policy.describe(),
                )
            )
        )
    return rankings, pairs, verdicts
