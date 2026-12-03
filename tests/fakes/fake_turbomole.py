"""Synthetic stand-in for TURBOMOLE ``ridft``/``jobex`` used only by unit tests.

It reads the control file written by the input builder and writes outputs in the native
layout (control groups, ridft output markers, jobex convergence files and a .cosmo file)
so that the runner and validators can be exercised without licensed software. Nothing it
writes is a physical result. Behavior is switched with FAKE_TM_MODE:

ok (default), scf_fail, scf_fail_unless_rescued, geo_fail, proton_transfer,
wrong_occupation, crash, sleep
"""

from __future__ import annotations

import os
import re
import sys
import time
from pathlib import Path

BOHR = 0.529177210903


def read(path: str) -> str:
    return Path(path).read_text()


def coord_atoms(text: str):
    atoms = []
    body = text.split("$coord", 1)[1]
    for line in body.splitlines()[1:]:
        if line.startswith("$"):
            break
        p = line.split()
        if len(p) >= 4:
            atoms.append([float(p[0]), float(p[1]), float(p[2]), p[3]])
    return atoms


def write_coord(atoms) -> None:
    lines = ["$coord"] + [f"{x:20.14f}  {y:20.14f}  {z:20.14f}      {e}" for x, y, z, e in atoms]
    Path("coord").write_text("\n".join(lines + ["$end"]) + "\n")


def control_value(control: str, pattern: str) -> str | None:
    m = re.search(pattern, control, re.M)
    return m.group(1) if m else None


def ridft(mode: str) -> int:
    control = read("control")
    charge = float(control_value(control, r"^\$eht\s+charge=(\S+)") or 0)
    cosmo_out = control_value(control, r"^\$cosmo_out\s+file=(\S+)") or "out.cosmo"
    basis = control_value(control, r"basis = \w+ (\S+)") or "unknown"
    fine = "$cosmo_isorad" in control
    atoms = coord_atoms(read("coord"))
    if mode == "proton_transfer":
        h = next((i for i, a in enumerate(atoms) if a[3] == "h"), None)
        if h is not None:
            atoms[h][0] += 3.0 / BOHR
            write_coord(atoms)
    print(" ridft (fake) : TURBOMOLE rev. V0-fake compiled never")
    if mode == "scf_fail_unless_rescued" and "automatic=.1" in control:
        # Like native ridft for bare Cu2+: exits 0 but reports no SCF convergence.
        print(" ATTENTION: ridft did not converge! ")
        print("   ****  ridft : all done  ****")
        return 0
    if mode == "scf_fail":
        print(" ATTENTION: ridft did not converge")
        print(" ridft ended abnormally")
        return 1
    if mode == "crash":
        return 13
    if mode == "sleep":
        time.sleep(30)
    energy = -100.0 - 0.5 * len(atoms) - 0.001 * sum(abs(a[0]) for a in atoms)
    print("   convergence criteria satisfied after     9 iterations")
    print(f"                 |  total energy      =   {energy:.11f}  |")
    print("   ****  ridft : all done  ****")
    if mode == "wrong_occupation":
        control = re.sub(
            r"\$closed shells\n.*\n",
            "$uhf\n$alpha shells\n a 1-5 ( 1 )\n$beta shells\n a 1-3 ( 1 )\n",
            control,
        )
    control = control.replace(
        "$end",
        f"$charge from ridft\n          {charge:.3f} (not to be modified here)\n"
        "$energy      SCF               SCFKIN            SCFPOT\n"
        f"     1 {energy:.9f}  0.0  0.0\n$end",
    )
    Path("control").write_text(control)
    n_seg = 4
    segs = []
    area_each = 5.0  # A^2
    q_each = -charge / (n_seg * len(atoms))
    for i, (x, y, z, _e) in enumerate(atoms, start=1):
        for k in range(n_seg):
            segs.append(
                f"{len(segs) + 1:5d}{i:5d}{x + k:15.9f}{y:15.9f}{z:15.9f}{q_each:15.9f}"
                f"{area_each:15.9f}{q_each / area_each:15.9f}{0.5:15.9f}"
            )
    area_bohr2 = area_each * len(segs) / BOHR**2
    radii = "\n".join(
        f"{i:4d} {x:18.14f} {y:18.14f} {z:18.14f}  {e:5s} 2.00000"
        for i, (x, y, z, e) in enumerate(atoms, start=1)
    )
    cav = "fine 1.0" if fine else "1.0"
    text = (
        f"""$info
prog.: ridft;A-mat. vers.:1.0;cav. vers.:{cav};ridft;b-p;{basis}
$cosmo
  epsilon=infinity
  nspa=  92
$cosmo_data
  nps=  {len(segs)}
  area=  {area_bohr2:.2f}
  volume=      100.00
$coord_rad
#atom   x                  y                  z             element  radius [A]
{radii}
$screening_charge
  cosmo      =  {-charge:.6f}
  correction =   0.000000
  total      =  {-charge:.6f}
$cosmo_energy
  Total energy [a.u.]            =    {energy:.10f}
  Dielectric energy [a.u.]       =       -0.1000000000
$segment_information
# n atom position charge area charge/area potential
#
"""
        + "\n".join(segs)
        + "\n"
    )
    Path(cosmo_out).write_text(text)
    Path("error.output").write_text(" ridft ended normally\n")
    return 0


def jobex(mode: str) -> int:
    with open("job.last", "w") as fh:
        old = sys.stdout
        sys.stdout = fh
        try:
            rc = ridft("ok" if mode == "geo_fail" else mode)
        finally:
            sys.stdout = old
    if rc != 0 or mode == "geo_fail":
        if mode == "geo_fail":
            # Like an optimizer that stopped at its cycle limit: the geometry moved.
            atoms = coord_atoms(read("coord"))
            atoms[0][2] += 0.01
            write_coord(atoms)
        Path("not.converged").write_text("$convcrit\n$convergence not reached\n$end\n")
        msg = (
            "failed\n"
            if mode == "geo_fail"
            else ("ERROR: your energy calculation did not converge !!\n")
        )
        Path("GEO_OPT_FAILED").write_text(msg)
        return 0 if mode == "geo_fail" else rc
    Path("converged").write_text("$convcrit\n$convergence reached\n$end\n")
    Path("GEO_OPT_CONVERGED").write_text("converged\n")
    print("CONVERGENCY CRITERIA FULFILLED IN CYCLE 2")
    return 0


def main() -> int:
    prog = Path(sys.argv[1]).name
    mode = os.environ.get("FAKE_TM_MODE", "ok")
    if prog == "sysname":
        print("fakearch")
        return 0
    if prog == "ridft":
        return ridft(mode)
    if prog == "jobex":
        return jobex(mode)
    print(f"unknown fake program {prog}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
