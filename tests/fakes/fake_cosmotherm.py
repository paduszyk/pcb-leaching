"""Synthetic stand-in for the COSMOtherm executable, used only by unit tests.

It reads ``job.inp`` as written by the input builder and writes ``job.out``/``job.tab`` (and
``.prf``/``.pot`` when requested) in the layout the manual shows (Examples 4-2 and 4-3). The
numbers are arbitrary: nothing here is a COSMO-RS result, and passing tests against it is not
evidence that the parsers handle native 2026 files. The behavior is read from a file
``mode`` next to the executable (the runner passes a minimal environment):

ok (default), error35, kcal, missing_tab, nonzero, tab_disagree, unfinished
"""

from __future__ import annotations

import re
import sys
from pathlib import Path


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
    for n, mix in enumerate(mixtures, start=1):
        t = float(re.search(r"tk=(\S+)", mix).group(1))
        out += [f" Results for mixture  {n}", " ------", f" Temperature  :  {t:.3f} K"]
        tab += [
            f" Property  job {n} : Mixture - compound properties ;",
            f" Settings  job {n} : T= {t:.2f} K ; (synthetic) ;",
            f" Units     job {n} : Energies in kJ/mol ; Area in nm^2 ;",
            " ",
            "  Nr Compound mu log10(p) Area",
        ]
        for i, c in enumerate(compounds, start=1):
            mu = -1.0 * i - 0.01 * n
            out += [
                f" Compound:  {i}  ({c})",
                f" Chemical potential of the compound in the mixture :  {mu:.5f} {unit}",
                f" Free energy of molecule in mix (E_COSMO+dE+Mu)  :  {mu - 1000:.5f} {unit}",
            ]
            tab_mu = mu + (0.5 if mode == "tab_disagree" else 0.0)
            tab.append(f"{i} {c} {tab_mu:.5f} NA {0.1 * i:.5f}")
        tab.append("")
    out.append(" WARNING: synthetic warning for test purposes")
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
        for i, path in enumerate(paths, start=1):
            prf.append(f"# Sigma profile (s [e/nm^2], p(s)) for {path}")
            prf += [f"{-1 + 0.1 * k:10.3f}{10.0 * i / 21:10.3f}" for k in range(21)]
        Path(f"{stem}.prf").write_text("\n".join(prf) + "\n")
    if "spot" in globals_:
        Path(f"{stem}.pot").write_text("synthetic potential\n")
    return 3 if mode == "nonzero" else 0


if __name__ == "__main__":
    sys.exit(main())
