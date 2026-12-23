#!/usr/bin/env python3
"""Convert a bou.in file to the equivalent namelist file.

    python3 bou2nml.py [bou.in [input.nml]]

The code reads input.nml instead of bou.in when both exist. An existing output file is
not overwritten.
"""
import os
import sys

# value lines of bou.in, in order: comment, names
BLOCKS = [
    ("grid size, scheme (NSST=3: RK3), variable dt, restart", "NTM NZM NRM NSST IDTV NREAD"),
    ("run length", "NTST TOUT TMAX IRESET WALLTIMEMAX"),
    ("geometry and radial grid", "ALX3D RINT REXT ISTR STR3 LAMB"),
    ("wall velocities, modulation of the inner wall", "VIROTINT VIROTEXT AMPL_PERT FREQ_PERT"),
    ("1/nu, 2*Omega_rf, divergence limit, CFL", "INV_NU ROTP RESID CFLMAX"),
    ("statistics", "TSTA STAREAD"),
    ("time step and velocity limits", "DTMIN DTMAX VMAX CFLLIM"),
    ("2D output", "NOUT_RCUT OUT_THCUT OUT_STWAVE TFRAME2D"),
    ("3D output", "OUT_3DFIELD TFRAME3D"),
    ("slip pattern on the inner wall", "MINSTRT MINSTRZ MULTMIN"),
    ("rotating frame: overrides VIROTINT, VIROTEXT, INV_NU and ROTP if IROTFRAME=1",
     "IROTFRAME RE_S R_OMEGA"),
]


def main():
    if len(sys.argv) > 3 or "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    src = sys.argv[1] if len(sys.argv) > 1 else "bou.in"
    dst = sys.argv[2] if len(sys.argv) > 2 else "input.nml"
    with open(src) as f:
        values = f.read().splitlines()[1::2]            # every other line is a header
    out = ["&input"]
    for i, (comment, names) in enumerate(BLOCKS):
        names = names.split()
        if i == len(BLOCKS) - 1 and (len(values) <= i or not values[i].strip()):
            break                                       # optional last block
        vals = values[i].replace(",", " ").split() if i < len(values) else []
        if len(vals) < len(names):
            sys.exit(f"{src}, line {2 * i + 2}: expected {len(names)} values ({' '.join(names)})")
        out.append(f"  ! {comment}")
        out += [f"  {n:<11} = {v}" for n, v in zip(names, vals)]
    out.append("/")
    try:
        with open(dst, "x", newline="\n") as f:
            f.write("\n".join(out) + "\n")
    except FileExistsError:
        sys.exit(f"{dst} exists, not overwritten")
    print(f"wrote {os.path.abspath(dst)}")


if __name__ == "__main__":
    main()
