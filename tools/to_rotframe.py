#!/usr/bin/env python3
"""Convert a Taylor-Couette-AFiD restart (continua_*.h5) to the rotating-frame
(Re_s, R_Omega) formulation used with IROTFRAME=1 in the input file.

Target frame: cylinders move with inner +1/2, outer -1/2 (velocity unit U = u_i - u_o),
length unit r_i (unchanged), so
    Re_s    = |U| d / nu
    R_Omega = 2 Omega_rf d / U      (Dubrulle et al. 2005 convention)

Source frame: wall velocities V_i, V_o and frame rotation ROTP_src = 2 Omega_src
(V_i = VIROTINT, V_o = VIROTEXT, ROTP_src = 0 for a lab-frame run).

Transformation, with dOm = (V_i + V_o)/(r_i + r_o) the extra frame rotation:
    U    = V_i - V_o + dOm (r_o - r_i)
    qt'  = s (qt - dOm r) / |U|,   qr' = qr/|U|,   qz' = qz/|U|,   t' = t |U|
with s = sign(U). If s < 0 (omega_o > omega_i in the source, e.g. pure OCR) the field is
mirrored theta -> -theta so that the inner cylinder moves at +1/2 (R_Omega is invariant
under the mirror). Staggering: qt lives on theta faces tc(i) = (i-1)/dxt, qr/qz on
centres tm(i) = (i-1/2)/dxt.

Arrays are processed one azimuthal plane at a time (~8 MB per plane for O2), so memory
use is small.

Usage examples
  # 2016 O2 restart (old file names, old master without nth/istr/...):
  python3 to_rotframe.py --src /path/contbak --dst /path/rundir \
      --old-names --vi 0.0 --vo 1.1 --rotp 0.0 --ren 2.0e6 --istr 6 --str 25.0
  # restart written by this code version (frame info read from continua_master.h5):
  python3 to_rotframe.py --src run_lab --dst run_rot
  # 2017-18 rotating-frame code (K_0 runs): already in the +-1/2 frame, but its ROMEGA has
  # the opposite sign (Coriolis +romeg*u_r in the theta equation), so ROTP = -ROMEGA_old
  # (in code units, i.e. divided by d); here also squeezed from Gamma = 2.33 to 2.09:
  python3 to_rotframe.py --src K_0/Eta0909_Re3E4/N20/Ro009 --dst seed --old-names       --vi 0.5 --vo -0.5 --rotp 0.9091 --ren 361200 --istr 6 --str 20 --alx3 0.2094

Axial rescaling (--alx3): the field is mapped onto a box of a different height by
stretching z by c = alx3_new/alx3_old, with qz' = c qz so that the discrete divergence is
unchanged (the theta and r terms are untouched, and dqz'/dz' = dqz/dz). The array sizes
stay the same; the code's restart interpolation then changes the resolution. Use it only to
make a seed: it changes the axial wavelength of the rolls by the factor c.
"""
import argparse
import os
import sys

import h5py
import numpy as np


def scalar(f, name):
    return f[name][()].ravel()[0] if name in f else None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", required=True, help="directory with the source restart")
    ap.add_argument("--dst", required=True, help="output directory")
    ap.add_argument("--old-names", action="store_true",
                    help="source files are continua_q1/q2/q3 (theta/radial/axial), 2016 code")
    ap.add_argument("--vi", type=float, help="source VIROTINT (default: from master)")
    ap.add_argument("--vo", type=float, help="source VIROTEXT (default: from master)")
    ap.add_argument("--rotp", type=float, help="source ROTP = 2 Omega_src (default: from master, else 0)")
    ap.add_argument("--ren", type=float, help="source 1/NU (default: from master Ren/ren)")
    ap.add_argument("--istr", type=int, help="radial stretching type (default: from master)")
    ap.add_argument("--str", type=float, dest="strv", help="radial stretching (default: from master)")
    ap.add_argument("--alx3", type=float, dest="alx3_new",
                    help="target axial length: rescale z (and qz) onto a box of this height")
    ap.add_argument("--dry-run", action="store_true", help="only print the parameters")
    a = ap.parse_args()

    names = ("q1", "q2", "q3") if a.old_names else ("qt", "qr", "qz")
    src = {k: os.path.join(a.src, f"continua_{n}.h5") for k, n in zip(("qt", "qr", "qz"), names)}

    with h5py.File(os.path.join(a.src, "continua_master.h5"), "r") as m:
        get = lambda n, alt=None: scalar(m, n) if n in m else (scalar(m, alt) if alt else None)
        time = float(get("time"))
        vi = a.vi if a.vi is not None else get("virotint")
        vo = a.vo if a.vo is not None else get("virotext")
        rotp = a.rotp if a.rotp is not None else get("romeg", "Romega")
        ren = a.ren if a.ren is not None else get("ren", "Ren")
        istr = a.istr if a.istr is not None else get("istr")
        strv = a.strv if a.strv is not None else get("str")
        rc = m["rc"][()] if "rc" in m else None
        tm = m["tm"][()] if "tm" in m else None
        zm = m["zm"][()] if "zm" in m else None
        lamb = get("lamb")
        alx3 = get("alx3")
    if rc is None:
        cf = os.path.join(a.src, "cordin_info.h5")
        if not os.path.exists(cf):
            sys.exit("no radial grid: need 'rc' in continua_master.h5 or cordin_info.h5 in --src")
        with h5py.File(cf, "r") as c:
            rc = c["rc"][()]
            tm = c["tm"][()] if tm is None else tm
            zm = c["zm"][()] if zm is None else zm
    missing = [n for n, v in (("vi", vi), ("vo", vo), ("ren", ren), ("istr", istr), ("str", strv))
               if v is None]
    if missing:
        sys.exit(f"missing source parameters, pass them explicitly: {missing}")
    rotp = 0.0 if rotp is None else float(rotp)

    with h5py.File(src["qt"], "r") as f:
        nthm, nzm, nr = f["var"].shape
    rc = np.asarray(rc, dtype=float)
    assert rc.size == nr, f"grid has {rc.size} radial points, field has {nr}"
    ri, ro = rc[0], rc[-1]
    d = ro - ri
    if lamb is None:
        lamb = 2 * np.pi / (2 * tm[0] * nthm)
    if alx3 is None:
        alx3 = 2 * zm[0] * nzm

    c_z = 1.0 if a.alx3_new is None else a.alx3_new / alx3

    # --- frame change -------------------------------------------------------------
    dOm = (vi + vo) / (ri + ro)
    U = vi - vo + dOm * (ro - ri)
    s = 1.0 if U > 0 else -1.0
    aU = abs(U)
    om_new = rotp / 2 + dOm                 # frame angular velocity, source units
    res = aU * d * ren
    R_om = 2 * om_new * d / U
    eta = ri / ro
    re_i = ri * (vi / ri + rotp / 2) * d * ren
    re_o = ro * (vo / ro + rotp / 2) * d * ren

    print(f"source: V_i={vi} V_o={vo} ROTP={rotp} 1/nu={ren:g}  -> Re_i={re_i:.6g} Re_o={re_o:.6g}"
          f"  (eta={eta:.4f})")
    print(f"extra frame rotation dOm={dOm:.6g}, U={U:.6g}, mirror theta: {s < 0}")
    print(f"target bou.in block:   IROTFRAME  RE_S  R_OMEGA\n"
          f"                         1  {res:.10g}  {R_om:.10g}\n"
          f"       or in input.nml: IROTFRAME = 1, RE_S = {res:.10g}, R_OMEGA = {R_om:.10g}")
    print(f"  (gives 1/NU = {res / d:.10g}, ROTP = {R_om / d:.10g}); time {time:.6g} -> {time * aU:.6g}")
    print(f"grid: nth={nthm + 1} nz={nzm + 1} nr={nr} istr={istr} str={strv} alx3={alx3:.6g} "
          f"lamb={lamb:.6g}")
    if c_z != 1.0:
        print(f"axial rescale: alx3 {alx3:.6g} -> {a.alx3_new:.6g} (Gamma {alx3 / d:.4g} -> "
              f"{a.alx3_new / d:.4g}), z and qz scaled by {c_z:.6g}")
    if a.dry_run:
        return

    os.makedirs(a.dst, exist_ok=True)
    rm = 0.5 * (rc[:-1] + rc[1:])
    r_qt = np.append(rm, ro)                 # qt(1:nrm) at rm, qt(nr) is unused padding
    face = lambda i: (nthm - i) % nthm if s < 0 else i      # theta -> -theta on faces
    cent = lambda i: nthm - 1 - i if s < 0 else i           # theta -> -theta on centres

    for key, mapping in (("qt", face), ("qr", cent), ("qz", cent)):
        out = os.path.join(a.dst, f"continua_{key}.h5")
        if os.path.abspath(out) == os.path.abspath(src[key]):
            sys.exit("refusing to overwrite the source file")
        with h5py.File(src[key], "r") as fi, h5py.File(out, "w") as fo:
            vin = fi["var"]
            vout = fo.create_dataset("var", shape=vin.shape, dtype="f8")
            for i in range(nthm):
                p = vin[mapping(i)]
                if key == "qt":
                    p = s * (p - dOm * r_qt[None, :]) / aU
                elif key == "qz":
                    p = c_z * p / aU
                else:
                    p = p / aU
                vout[i] = p
        print(f"wrote {out}")

    with h5py.File(os.path.join(a.dst, "continua_master.h5"), "w") as m:
        w = lambda n, v, t: m.create_dataset(n, data=np.array([v], dtype=t))
        for n, v in (("nth", nthm + 1), ("nz", nzm + 1), ("nr", nr), ("istr", istr),
                     ("irotframe", 1)):
            w(n, int(v), np.int32)
        for n, v in (("time", time * aU), ("str", strv), ("rint", ri), ("rext", ro),
                     ("alx3", alx3 * c_z), ("lamb", lamb), ("ren", res / d), ("romeg", R_om / d),
                     ("virotint", 0.5), ("virotext", -0.5)):
            w(n, float(v), np.float64)
    print(f"wrote {os.path.join(a.dst, 'continua_master.h5')}")


if __name__ == "__main__":
    main()
