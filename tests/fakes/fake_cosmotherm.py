"""Synthetic stand-in for the COSMOtherm executable, used only by unit tests.

It reads ``job.inp`` as written by the input builder and writes ``job.out``/``job.tab`` (and
``.prf``/``.pot`` when requested) in the layout the manual shows (Examples 4-2 and 4-3). The
numbers are arbitrary: nothing here is a COSMO-RS result, and passing tests against it is not
evidence that the parsers handle native 2026 files. The behavior is read from a file
``mode`` next to the executable (the runner passes a minimal environment):

ok (default), clean (no synthetic warning), error35, kcal, missing_tab, nonzero,
tab_disagree, unfinished
"""

from __future__ import annotations

import re
import sys
from pathlib import Path


def val(name: str) -> float:
    """Deterministic synthetic number per compound; a COSMObase reference "ref_x" gets the
    same value as "x" so that benchmark comparisons pass."""
    base = name.removeprefix("ref_")
    return -(sum(ord(c) for c in base) % 50) / 10 - 1.0


def main() -> int:
    mode_file = Path(globals().get("MODE_FILE", "mode"))
    mode = mode_file.read_text().strip() if mode_file.is_file() else "ok"
    inp = Path(sys.argv[1])
    stem = inp.stem
    lines = inp.read_text().splitlines()
    globals_ = (lines[0] + " " + lines[1]).lower().split()
    clines = [ln for ln in lines[3:] if ln.startswith("f=")]
    compounds = [re.search(r"comp=(\S+)", ln).group(1) for ln in clines]
    paths = [
        re.search(r'fdir="([^"]+)"', ln).group(1) + "/" + re.search(r'f="([^"]+)"', ln).group(1)
        for ln in clines
    ]
    mixtures = [ln for ln in lines[3:] if ln.startswith("tk=")]
    unit = "kcal/mol" if mode == "kcal" else "kJ/mol"
    ctd = re.search(r"ctd=(\S+)", lines[0]).group(1)
    out = [
        " BIOVIA COSMOtherm 2026 (build: synthetic )",
        f" Reading COSMOtherm parameter file {ctd} from directory /synthetic/",
        " Info: # synthetic placeholder #",
        "",
    ]
    if mode == "error35":
        out.append(" ERROR: QM computation level found in a molecule differs from QM level !")
        Path(f"{stem}.out").write_text("\n".join(out) + "\n")
        print("error= 35 : ERROR: QM computation level found in a molecule differs")
        return 35
    tab = []
    n_out = 0
    for n, mix in enumerate(mixtures, start=1):
        t = float(re.search(r"tk=(\S+)", mix).group(1))
        if " gamma " in f" {mix} ":
            tab += [
                f" Property  job {n} : Activity coefficients ln(gamma) ;",
                f" Settings  job {n} : T= {t:.2f} K ;",
                " ",
                "  Nr Compound ln(gamma)",
            ]
            tab += [f"{i} {c} {-0.1 * i:.8f}" for i, c in enumerate(compounds, start=1)]
            tab.append("")
            continue
        if "nsalt=" in mix:
            names = re.search(r"nsalt=\{([^}]*)\}", mix).group(1).split()
            nus = [int(v) for v in re.search(r"salt_n=\{([^}]*)\}", mix).group(1).split()]
            comp = dict(zip(names, nus, strict=True))
            native = "".join(f"{c}[{comp[c]}]" for c in sorted(comp))
            solv = sum(k * (val(c) - 0.01) for c, k in comp.items())
            tab += [
                f" Property  job {n} : Solubility of salt {native} ;",
                f" Settings  job {n} : T= {t:.2f} K ;",
                f" General   job {n} : synthetic ;",
                " ",
                "  Nr Compound w_solub log10(x_solub) mu(self) mu(solv) DG_fus MolWeight log10(S)",
                f"   1 {native} 0.5 -1.0 {solv + 3:.8f} {solv:.8f} 0.00000000 100.0 0.1",
                "",
            ]
            continue
        n_out += 1
        out += [f" Results for mixture  {n_out}", " ------", f" Temperature  :  {t:.3f} K"]
        tab += [
            f" Property  job {n} : Mixture - compound properties ;",
            f" Settings  job {n} : T= {t:.2f} K ; (synthetic) ;",
            f" Units     job {n} : Energies in kJ/mol ; Area in nm^2 ;",
            " ",
            "  Nr Compound mu log10(p) Area Volume",
        ]
        for i, c in enumerate(compounds, start=1):
            mu = val(c) - 0.01 * n
            out += [
                f" Compound:  {i}  ({c})",
                f" Chemical potential of the compound in the mixture :  {mu:.5f} {unit}",
                f" Free energy of molecule in mix (E_COSMO+dE+Mu)  :  {mu - 1000:.5f} {unit}",
            ]
            tab_mu = mu + (0.5 if mode == "tab_disagree" else 0.0)
            tab.append(f"{i} {c} {tab_mu:.5f} NA {-0.1 * val(c):.5f} {-0.01 * val(c):.5f}")
        tab.append("")
    if mode != "clean":
        out.append(" WARNING: synthetic warning for test purposes")
    for i, c in enumerate(compounds, start=1):
        if c.removeprefix("ref_").startswith(("cu", "ag", "sn")):
            out.append(
                f" Note: Elements with low quality parametrization detected in compound {i}"
                " conformer 1"
            )
    Path(f"{stem}.out").write_text("\n".join(out) + "\n")
    status = "running" if mode == "unfinished" else "finished"
    Path(f"{stem}_status.xml").write_text(
        "<job><compounds><status>finished</status><number>1</number><number_read>1"
        "</number_read></compounds><properties><status>" + status + "</status><number>"
        f"{len(mixtures)}</number><number_finished>{len(mixtures)}</number_finished>"
        "</properties></job>\n"
    )
    if mode != "missing_tab":
        Path(f"{stem}.tab").write_text("\n".join(tab) + "\n")
    if "sprf" in globals_:
        prf = []
        for c, path in zip(compounds, paths, strict=True):
            prf.append(f"# Sigma profile (s [e/nm^2], p(s)) for {path}")
            prf += [f"{-1 + 0.1 * k:10.3f}{-10.0 * val(c) / 21:10.3f}" for k in range(21)]
        Path(f"{stem}.prf").write_text("\n".join(prf) + "\n")
    if "spot" in globals_:
        t0 = float(re.search(r"tk=(\S+)", mixtures[0]).group(1))
        pot = [f"# Sigma potential (s [e/nm^2], mu(s) [kJ/mol nm^2]) Settings: T= {t0:.2f} K, ;"]
        pot += [f"{-3 + 0.1 * k:10.3f}{-1.0 * k:13.3f}" for k in range(61)]
        Path(f"{stem}.pot").write_text("\n".join(pot) + "\n")
    return 3 if mode == "nonzero" else 0


if __name__ == "__main__":
    sys.exit(main())
