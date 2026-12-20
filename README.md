# TaylorCouette-AFiD
Clean version of Taylor-Couette code with AFiD routine names

There are three velocity components, azimuthal-radial-axial. The radial velocity component Q_r is written as r*v_r as proposed in Verzicco and Orlandi (JCP, 1996). The code is written in a semiimplicit manner, and paralelized according to the same directives as the Rayleigh-Benard AFiD code (van der Poel et al., C&F 2015).

The code runs by reading the options in bou.in: 

NTM/NZM/NRM, resolution in the theta-z-r direction

NSST - Choose between 3rd order Runge-Kutta (3) or second order Adams-Bashworth (1)

IDTV - Variable timestep (1) or fixed timestep (0)

NREAD - 0 means restart simulation, 1 means read old files

NTST - maximum number of timesteps before quitting

TOUT - simulation time at which the code outputs data & calculates statistics

TMAX - maximum simulation time before quitting

IRESET - reset logs if 1, if 0 append

WALLTIMEMAX - maximum wall time (real world time) before quitting

The code quits on either NTST, TMAX or WALLTIMEMAX, whichever of the three is satisfied before

ALX3D - Periodic length in the axial direction

RINT - Inner cylinder radius, leave as 1

REXT - Outer cylinder radius

ISTR/STR3 - Grid clustering near the inner/outer cylinders

LAMB - Rotational symmetry imposed

VIROTINT/VIROTEXT - rotation velocity of inner and outer cylinder

AMPL_PERT - amplitude of the inner cylinder oscillation

FREQ_PERT - frequency of the inner cylinder perturbation (in time, not in rad/s)

The inner cylinder velocity is VIROTINT + AMPL_PERT · sin(2pi · FREQ_PERT · time)

1/NU - inverse of the kinematic viscosity

ROTP - rotation parameter

RESID - maximum divergence of the field before crashing

CFLMAX - maximum cfl to determine time-step in variable time-step

TSTA - time at which the code begins to take statistics

STAREAD - read the statistics from the previous run, and append (the code outputs in stats the mean & rms velocity fields)

DTMIN - minimum/maximum time step size for variable time-step

VMAX - maximum velocity before code stop

CFLLIM - maximum CFL for fixed time-step before code stop

Output options are the following:

1. Two-dimensional slabs, outputted every TFRAME2D

(a) Constant R cuts are enabled by the NOUT_RCUT flag in bou.in, which sets the number of cuts to output, from 0 to 9. The approximate location of the rcuts are set in rcuts.in, and the real r-index of the cuts is outputted in rcuts/rcutslocs.out. 

(b) Constant Azimuth cuts are enabled by the OUT_THCUT and are outputted in thcuts/

(c) Streamwise (azimuthal) averages are enabled by OUT_STWAVE and are outputted in stave/

2. Full three dimensional flowfields, outputted every TFRAME3D, and are enabled by OUT_3DFIELD.

## Rotating-frame formulation (Re_s, R_Omega)

An optional last block in bou.in switches to the convective frame of Dubrulle et al. (2005),
as used in Sacco, Verzicco & Ostilla-Mónico (JFM 870, 2019): the cylinders move with
inner +U/2, outer -U/2 and the differential rotation enters as a Coriolis force.

     IROTFRAME   RE_S          R_OMEGA
       1         209523.8095   -0.1

With IROTFRAME=1 (lengths in r_i, velocities in U, d = REXT-RINT): VIROTINT=+0.5, VIROTEXT=-0.5,
1/NU = Re_s/d and ROTP = 2 Omega_rf = R_Omega/d; the values on those lines are ignored. Without
the block (or IROTFRAME=0) everything is as before. R_Omega = (1-eta)(Re_i+Re_o)/(Re_i-eta Re_o):
pure inner rotation 1-eta, Rayleigh line 1, pure outer rotation (eta-1)/eta.

tools/to_rotframe.py converts a restart (lab or rotating frame, including the 2016 continua_q1/q2/q3
format) to this frame and prints the Re_s, R_Omega block to use. continua_master.h5 now also
stores ren, romeg, virotint, virotext and irotframe.

## Fixes

* OpenMP: ImplicitAndUpdateQZ had udxz and ocylsl PRIVATE (uninitialised inside the region:
  the run diverged at the first step even with one thread); SolveImpEqnUpdate_QT/QZ shared the
  per-point LU work arrays between threads (data race); SolveImpEqnUpdate_QT lacked ren in
  DEFAULT(NONE). OpenMP runs are now bit-identical to MPI-only runs.
* ImplicitAndUpdateQZ: interior loop ran to nrm, so the outer-wall cell used the current instead
  of the previous RK sub-step explicit term (small effect, ~1e-6 relative).
* Fixed time step (IDTV=0) never set dt (stayed 0, run never advanced); now dt=DTMAX and the
  run stops if the CFL exceeds CFLLIM.
* Grid interpolation on restart (interp.F90, ReadFlowField.F90) rewritten: the old routine used
  only the lower radial node, swapped the qr/qz staggering, filled pencil-edge and periodic halos
  by linear extrapolation (results depended on the number of MPI ranks), mis-sized the old index
  ranges (integer division) and read out of bounds when coarsening by 2. The new routine reads
  exactly the old planes each rank needs (with periodic wrap), uses the correct staggering, and
  works for any resolution ratio and for istr = 0, 4, 6.
* Startup printout: R_Omega sign corrected; lab-frame Re_i, Re_o also printed.
