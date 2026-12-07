"""Deterministic native input generation for one TURBOMOLE stage.

The control file reproduces the groups and values that TmoleX 2026 writes for the vendor
template (see ``definitions/turbomole_protocols.yaml``), plus an explicit occupation for the
target multiplicity. Basis, auxiliary-basis and ECP data come only from harvested native
blocks. Any missing piece raises :class:`InputBlocked` with a reason; nothing is guessed.
"""

from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass

from pcb_leaching.chemistry import element_table
from pcb_leaching.errors import PcbLeachingError
from pcb_leaching.turbomole.basisdata import EvidenceStore
from pcb_leaching.turbomole.native import (
    Atom,
    BasisBlock,
    DataGroup,
    group_settings,
    parse_atom_assignments,
    parse_datagroups,
    write_basis_file,
    write_coord,
)
from pcb_leaching.turbomole.protocols import Common, ResolvedStage


class InputBlocked(PcbLeachingError):
    """The stage cannot be prepared for this species without guessing."""


@dataclass(frozen=True)
class ElectronCount:
    total: int  # all-electron count of the charged species
    core: int  # electrons replaced by ECPs
    valence: int
    alpha: int
    beta: int
    multiplicity: int

    @property
    def closed_shell(self) -> bool:
        return self.multiplicity == 1


def count_electrons(
    elements: list[str], charge: int, multiplicity: int, ncore: dict[str, int]
) -> ElectronCount:
    table = element_table()
    unknown = sorted(set(elements) - set(table))
    if unknown:
        raise InputBlocked(f"element(s) {unknown} are not in the project element table")
    total = sum(table[e].atomic_number for e in elements) - charge
    core = sum(ncore.get(e, 0) for e in elements)
    valence = total - core
    unpaired = multiplicity - 1
    if valence <= 0:
        raise InputBlocked(
            f"no valence electrons left: {total} electrons, {core} in ECP cores "
            f"({', '.join(f'{e} ncore={n}' for e, n in sorted(ncore.items()))})"
        )
    if multiplicity < 1 or unpaired > valence or (valence - unpaired) % 2:
        raise InputBlocked(
            f"multiplicity {multiplicity} is impossible for {valence} valence electrons"
        )
    alpha, beta = (valence + unpaired) // 2, (valence - unpaired) // 2
    if multiplicity > 1 and beta == 0:
        raise InputBlocked("open-shell species without beta electrons is not supported")
    return ElectronCount(total, core, valence, alpha, beta, multiplicity)


def _ranges(indices: list[int]) -> str:
    out, start, prev = [], None, None
    for i in sorted(indices):
        if start is None:
            start = prev = i
        elif i == prev + 1:
            prev = i
        else:
            out.append(f"{start}-{prev}" if prev != start else f"{start}")
            start = prev = i
    if start is not None:
        out.append(f"{start}-{prev}" if prev != start else f"{start}")
    return ",".join(out)


def _by_element(elements: list[str]) -> OrderedDict[str, list[int]]:
    groups: OrderedDict[str, list[int]] = OrderedDict()
    for i, e in enumerate(elements, start=1):
        groups.setdefault(e, []).append(i)
    return groups


@dataclass(frozen=True)
class StageInput:
    control: str
    basis: str
    auxbasis: str
    coord: str | None  # None for a stage whose geometry comes from its predecessor
    electrons: ElectronCount
    block_hashes: dict[str, str]  # "kind element name" -> sha256
    radii: dict[str, float]
    ecp: dict[str, str]  # element -> ECP name used
    block_sources: dict[str, list[str]]  # "kind element name" -> evidence set(s) or library file
    radius_quality: dict[str, str]  # element -> vendor quality flag of the radius, if known
    commands: list[list[str]]
    stdout_name: str


def build_stage_input(
    *,
    stage: ResolvedStage,
    common: Common,
    store: EvidenceStore,
    title: str,
    atoms: list[Atom] | None,
    elements: list[str],
    charge: int,
    multiplicity: int,
    monatomic: bool,
    radius_override: dict[str, float] | None = None,
    radius_override_label: str = "",
) -> StageInput:
    """Native inputs for one stage.

    ``radius_override`` (element -> radius in A) replaces the vendor COSMO radius of those
    elements; it is used by the sensitivity protocols and the amended production protocol
    BP_TZVP_MR (literature metal radii).
    """
    spec = stage.spec
    radius_override = radius_override or {}
    if spec.method != "dft":
        raise InputBlocked(f"{stage.key}: method {spec.method!r} is not supported by this backend")
    problems: list[str] = []
    basis_blocks: list[BasisBlock] = []
    jbas_blocks: list[BasisBlock] = []
    ecp_blocks: list[BasisBlock] = []
    hashes: dict[str, str] = {}
    sources: dict[str, list[str]] = {}
    quality: dict[str, str] = {}
    radii: dict[str, float] = {}
    ecp_names: dict[str, str] = {}
    ncore: dict[str, int] = {}
    for el in _by_element(elements):
        for kind, name, target in (
            ("basis", spec.basis, basis_blocks),
            ("jbas", spec.jbas, jbas_blocks),
        ):
            ref = store.block(kind, el, name)
            if ref is None:
                problems.append(store.block_problem(kind, el, name) or "unknown")
            else:
                target.append(ref.block)
                hashes[f"{kind} {el} {name}"] = ref.sha256
                sources[f"{kind} {el} {name}"] = list(ref.sources)
        # An ECP is used exactly when the native evidence contains one for this element and
        # family (TmoleX pairs def-* with def-ecp and def2-* with def2-ecp).
        if store.ecp_exists(el, spec.ecp):
            ref = store.block("ecp", el, spec.ecp)
            if ref is None:
                problems.append(store.block_problem("ecp", el, spec.ecp) or "unknown")
            else:
                ecp_blocks.append(ref.block)
                hashes[f"ecp {el} {spec.ecp}"] = ref.sha256
                sources[f"ecp {el} {spec.ecp}"] = list(ref.sources)
                ecp_names[el] = spec.ecp
                ncore[el] = ref.block.ncore or 0
        if el in radius_override:
            radii[el] = radius_override[el]
            quality[el] = radius_override_label or "override"
            continue
        r = store.radius(el)
        if r is None:
            problems.append(store.radius_problem(el) or "unknown")
        else:
            radii[el] = r
            q = getattr(store, "radius_quality", lambda _e: None)(el)
            if q:
                quality[el] = q
    if problems:
        raise InputBlocked("; ".join(sorted(set(problems))))
    electrons = count_electrons(elements, charge, multiplicity, ncore)

    by_el = _by_element(elements)
    g: list[str] = [f"$title    {title}", f"$operating system    {common.operating_system}"]
    g.append(f"$symmetry    {common.symmetry}")
    g.append("$coord    file=coord")
    g += ["$optimize", " internal off", " redundant off", " cartesian on", " global off"]
    g.append("$atoms")
    for el, idx in by_el.items():
        sym = el.lower()
        lines = [
            f"{sym} {_ranges(idx)}",
            f"   jbas = {sym} {spec.jbas}",
            f"   basis = {sym} {spec.basis}",
        ]
        if el in ecp_names:
            lines.append(f"   ecp = {sym} {ecp_names[el]}")
        g += [ln + " \\" for ln in lines[:-1]] + [lines[-1]]
    g.append("$basis    file=basis")
    if ecp_names:
        g.append("$ecp    file=basis")
    g.append("$jbas    file=auxbasis")
    g += ["$rij", "$marij", f"$ricore    {spec.ricore}"]
    if spec.maxcor_mib:
        g.append(f"$maxcor    {spec.maxcor_mib} MiB  per_core")
    g += ["$dft", f" functional {common.functional}", f" gridsize {common.gridsize}"]
    if spec.weight_derivatives:
        g.append(" weight derivatives")
    g += [f"$scfconv    {common.scfconv}", f"$scfiterlimit    {spec.scfiterlimit}"]
    g += [f"$scfdamp     {common.scfdamp}"]
    if common.scfdiis:
        g.append("$scfdiis")
    g.append(f"$scforbitalshift  {common.scforbitalshift}")
    if common.lastdiag:
        g.append("$lastdiag")
    g.append(f"$eht     charge={float(charge):.1f}")

    def shells(n: int, occ: int) -> str:
        # Native layout: " a       1-14   ( 1 )", or " a       1   ( 2 )" for one orbital.
        orbitals = "1" if n == 1 else f"1-{n}"
        return f" a       {orbitals}                                   ( {occ} )"

    if electrons.closed_shell:
        g += ["$closed shells", shells(electrons.alpha, 2)]
    else:
        g += ["$uhf", "$alpha shells", shells(electrons.alpha, 1)]
        g += ["$beta shells", shells(electrons.beta, 1)]
    g.append("$grad    file=gradient")
    g += ["$cosmo", f" rsolv={common.cosmo_rsolv}", f" refind={common.cosmo_refind}"]
    if spec.use_contcav:
        g.append(" use_contcav")
    g.append(f" {spec.cosmo_variant}")
    if spec.isorad:
        g.append("$cosmo_isorad")
    g += ["$cosmo_atoms", "#radii in Angstrom units"]
    for el in by_el:
        g += [f"{el.lower()} {_ranges(by_el[el])} \\", f"radius={radii[el]:g}"]
    g.append(f"$cosmo_out    file={spec.cosmo_out}")
    g.append("$end")
    control = "\n".join(g) + "\n"

    basis_text = write_basis_file("basis", basis_blocks)
    if ecp_blocks:
        # Native files keep $ecp in the basis file ("$ecp file=basis").
        basis_text = basis_text.replace("$end\n", "") + write_basis_file("ecp", ecp_blocks)
    if spec.geometry == "optimize" and not monatomic:
        commands = [["jobex", *spec.jobex_arguments]]
        stdout_name = "jobex.out"
    else:
        commands = [["ridft"]]
        stdout_name = "ridft.out"
    return StageInput(
        control=control,
        basis=basis_text,
        auxbasis=write_basis_file("jbas", jbas_blocks),
        coord=write_coord(atoms) if atoms is not None else None,
        electrons=electrons,
        block_hashes=hashes,
        radii=radii,
        ecp=ecp_names,
        block_sources=sources,
        radius_quality=quality,
        commands=commands,
        stdout_name=stdout_name,
    )


# --- semantic comparison with a native reference control -------------------------------------

# Groups written by the programs after a run, or TmoleX bookkeeping without physical effect.
POST_RUN_GROUPS = {
    "drvopt",
    "last",
    "xctype",
    "ssquare",
    "charge",
    "dipole",
    "energy",
    "subenergy",
    "orbital_max_rnorm",
    "scfmo",
    "uhfmo_alpha",
    "uhfmo_beta",
    "optinfo",
    "hessapprox",
    "actual",
    "convcrit",
    "convinfo",
    "rundimensions",
}
BOOKKEEPING_GROUPS = {"title", "subtitle", "tmole", "cosmo_out", "maxcor"}
# Groups this backend adds on purpose (declared deviations in the registry).
DECLARED_ADDITIONS = {"closed", "uhf", "alpha", "beta"}


def _normalized(groups: list[DataGroup]) -> dict[str, object]:
    out: dict[str, object] = {}
    for gr in groups:
        if gr.name in POST_RUN_GROUPS or gr.name in BOOKKEEPING_GROUPS:
            continue
        if gr.name in ("atoms", "cosmo_atoms"):
            out[gr.name] = sorted(
                (a.element, a.atoms, tuple(sorted(a.settings.items())))
                for a in parse_atom_assignments(gr)
            )
        elif gr.name in ("cosmo", "dft"):
            out[gr.name] = sorted(group_settings(gr).items())
        else:
            body = tuple(
                " ".join(ln.split()) for ln in gr.body if ln.strip() and not ln.startswith("#")
            )
            out[gr.name] = (" ".join(gr.args.split()), body)
    return out


@dataclass(frozen=True)
class ControlDifference:
    group: str
    generated: object
    reference: object
    declared: bool  # True for a documented, intended difference


def compare_controls(generated: str, reference: str) -> list[ControlDifference]:
    """Semantic differences between a generated and a native reference ``control``."""
    gen = _normalized(parse_datagroups(generated))
    ref = _normalized(parse_datagroups(reference))
    diffs = []
    for key in sorted(set(gen) | set(ref)):
        if gen.get(key) != ref.get(key):
            diffs.append(
                ControlDifference(
                    key, gen.get(key), ref.get(key), declared=key in DECLARED_ADDITIONS
                )
            )
    return diffs
