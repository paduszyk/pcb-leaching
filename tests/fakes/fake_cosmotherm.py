"""Synthetic stand-in for the COSMOtherm executable, used only by unit tests.

It reads ``job.inp`` as written by the input builder and writes ``job.out``/``job.tab`` (and
``.prf``/``.pot`` when requested) in the layout the manual shows (Examples 4-2 and 4-3). The
numbers are arbitrary: nothing here is a COSMO-RS result, and passing tests against it is not
evidence that the parsers handle native 2026 files. The behavior is read from a file
``mode`` next to the executable (the runner passes a minimal environment):

ok (default), error35, kcal, missing_tab, nonzero, tab_disagree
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
    compounds = [re.search(r"comp=(\S+)", ln).group(1) for ln in lines[3:] if ln.startswith("f=")]
    mixtures = [ln for ln in lines[3:] if ln.startswith("tk=")]
    unit = "kcal/mol" if mode == "kcal" else "kJ/mol"
    out = [" COSMOtherm (synthetic test double)", ""]
    if mode == "error35":
        out.append(" ERROR: QM computation level found in a molecule differs from QM level !")
        Path(f"{stem}.out").write_text("\n".join(out) + "\n")
        print("error= 35 : ERROR: QM computation level found in a molecule differs")
        return 35
    tab = []
    for n, mix in enumerate(mixtures, start=1):
        t = float(re.search(r"tk=(\S+)", mix).group(1))
        out += [f" Results for mixture  {n}", " ------", f" Temperature  :  {t:.3f} K"]
        tab += [f"Mixture {n} : T = {t:.2f} K (synthetic)", "Nr Compound Mu log10(p) H_int"]
        for i, c in enumerate(compounds, start=1):
            mu = -1.0 * i - 0.01 * n
            out += [
                f" Compound:  {i}  ({c})",
                f" Chemical potential of the compound in the mixture :  {mu:.5f} {unit}",
                f" Free energy of molecule in mix (E_COSMO+dE+Mu)  :  {mu - 1000:.5f} {unit}",
            ]
            tab_mu = mu + (0.5 if mode == "tab_disagree" else 0.0)
            tab.append(f"{i} {c} {tab_mu:.8f} [1.0] NA")
        tab.append("")
    out.append(" WARNING: synthetic warning for test purposes")
    Path(f"{stem}.out").write_text("\n".join(out) + "\n")
    if mode != "missing_tab":
        Path(f"{stem}.tab").write_text("\n".join(tab) + "\n")
    if "sprf" in globals_:
        Path(f"{stem}.prf").write_text("synthetic profile\n")
    if "spot" in globals_:
        Path(f"{stem}.pot").write_text("synthetic potential\n")
    return 3 if mode == "nonzero" else 0


if __name__ == "__main__":
    sys.exit(main())
