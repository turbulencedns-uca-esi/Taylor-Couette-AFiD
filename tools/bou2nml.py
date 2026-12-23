#!/usr/bin/env python3
"""Convert a bou.in file (and rcuts.in, if present beside it) to input.nml.

    python3 bou2nml.py [bou.in [input.nml]]

The code reads input.nml instead of bou.in when both exist. An existing output file is
not overwritten. A run with bou.in also writes the same information to input_used.nml.
"""
import os
import sys

# value lines of bou.in, in order: (group, name) of each value
G, T, P, W, R, O = "grid", "timestep", "physics", "walls", "run", "output"
LINES = [
    [(G, "nth"), (G, "nz"), (G, "nr"), (T, "nsst"), (T, "idtv"), (R, "nread")],
    [(T, "ntst"), (T, "tout"), (T, "tmax"), (R, "ireset"), (T, "walltimemax")],
    [(G, "height"), (G, "rint"), (G, "rext"), (G, "istr_r"), (G, "str_r"), (G, "lamb")],
    [(W, "v_inner"), (W, "v_outer"), (W, "ampl_pert"), (W, "freq_pert")],
    [(P, "inv_nu"), (P, "rotp"), (T, "resid"), (T, "cflmax")],
    [(O, "tsta"), (O, "staread")],
    [(T, "dtmin"), (T, "dtmax"), (T, "vmax"), (T, "cfllim")],
    [(O, "r_cuts"), (O, "out_thcut"), (O, "out_stwave"), (O, "tframe2d")],
    [(O, "out_3dfield"), (O, "tframe3d")],
    [(W, "minstrt"), (W, "minstrz"), (W, "multmin")],
    [(P, "irotframe"), (P, "re_s"), (P, "r_omega")],          # optional
]


def num(text):
    return float(text.lower().replace("d", "e"))


def main():
    if len(sys.argv) > 3 or "-h" in sys.argv or "--help" in sys.argv:
        sys.exit(__doc__)
    src = sys.argv[1] if len(sys.argv) > 1 else "bou.in"
    dst = sys.argv[2] if len(sys.argv) > 2 else "input.nml"
    with open(src) as f:
        values = f.read().splitlines()[1::2]            # every other line is a header
    out = {g: {} for g in (G, T, P, W, R, O)}
    for i, names in enumerate(LINES):
        if i == len(LINES) - 1 and (len(values) <= i or not values[i].strip()):
            break                                       # optional last block
        vals = values[i].replace(",", " ").split() if i < len(values) else []
        if len(vals) < len(names):
            sys.exit(f"{src}, line {2 * i + 2}: expected {len(names)} values "
                     f"({' '.join(n for _, n in names)})")
        for (group, name), v in zip(names, vals):
            out[group][name] = v

    t = out[T]
    t["walltimemax"] = repr(num(t["walltimemax"]) / 3600)     # seconds -> hours
    t["dt"] = t["dtmax"] if int(t["idtv"]) == 0 else t["dtmin"]
    ncut = min(int(out[O].pop("r_cuts")), 9)
    if ncut:
        rcuts = os.path.join(os.path.dirname(os.path.abspath(src)), "rcuts.in")
        if os.path.exists(rcuts):
            with open(rcuts) as f:
                radii = " ".join(f.read().splitlines()[1:]).replace(",", " ").split()
            out[O]["r_cuts"] = ", ".join(radii[:ncut])
        else:
            print(f"{rcuts} not found: no radial cuts")

    text = "".join(f"&{g}\n" + "".join(f"  {n} = {v}\n" for n, v in e.items()) + "/\n\n"
                   for g, e in out.items())
    try:
        with open(dst, "x", newline="\n") as f:
            f.write(text)
    except FileExistsError:
        sys.exit(f"{dst} exists, not overwritten")
    print(f"wrote {os.path.abspath(dst)}")


if __name__ == "__main__":
    main()
