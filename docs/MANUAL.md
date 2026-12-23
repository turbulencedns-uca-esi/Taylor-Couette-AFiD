# Taylor-Couette-AFiD — User manual

1. [Overview](#1-overview)
2. [Equations, units and parameters](#2-equations-units-and-parameters)
3. [Numerical method and grid](#3-numerical-method-and-grid)
4. [Building](#4-building)
5. [Running](#5-running)
6. [Input file: `input.nml` or `bou.in`](#6-input-file-inputnml-or-bouin)
7. [Input file `rcuts.in`](#7-input-file-rcutsin)
8. [Restarts, interpolation and frame conversion](#8-restarts-interpolation-and-frame-conversion)
9. [Output](#9-output)
10. [Exit codes and troubleshooting](#10-exit-codes-and-troubleshooting)
11. [Change log and known issues](#11-change-log-and-known-issues)

---

## 1. Overview

The code solves the incompressible Navier–Stokes equations between two coaxial cylinders
of radii r_i < r_o. The domain is:

- **Axial direction:** periodic, with period `ALX3D`.
- **Azimuthal direction:** periodic, covering 2π/`LAMB` (an imposed rotational
  symmetry).
- **Walls:** no-slip at both cylinders. The inner cylinder can optionally carry patches of
  free slip.

The flow can be computed in two frames:

- **Lab frame:** the input file gives each cylinder's wall velocity directly. Optionally,
  the frame can also rotate at a constant rate (`ROTP`).
- **Rotating frame:** the frame rotates so that the two cylinders move with equal and
  opposite speeds, ±U/2. The input file gives the shear Reynolds number Re_s and the
  rotation number R_Ω.

A run reads `input.nml` (or `bou.in`), either builds an initial condition or reads a restart, then
advances in time. During the run it writes log files, slices and statistics. On a normal
stop it writes a restart file (`continua_*.h5`) and accumulated statistics
(`stats/*.h5`).

## 2. Equations, units and parameters

### 2.1 Code units

- **Length unit:** the inner radius, so `RINT` = 1 and the gap is d = `REXT` − `RINT`.
  `RINT` = 1 is the only tested value.
- **Velocity unit:** whatever the wall velocities are expressed in. Typically one wall
  moves at speed 1, or the walls move at ±1/2 in the rotating frame.
- **Time unit:** length unit / velocity unit, i.e. r_i/U.
- **Viscosity:** `1/NU` is the inverse kinematic viscosity in these units.

The code solves

```
∂u/∂t + (u·∇)u + ROTP ẑ × u = −∇p + NU ∇²u ,   ∇·u = 0
```

where ẑ points along the cylinder axis. `ROTP` = 2Ω_rf is twice the frame rotation rate,
in code units. The centrifugal term is absorbed into the pressure. In cylindrical
components the Coriolis term is −`ROTP`·u_r in the u_θ equation and +`ROTP`·u_θ in the
u_r equation (see `ExplicitTermsQT.F90` and `ExplicitTermsQR.F90`).

Velocity components and storage:

| Array | Quantity |
|---|---|
| `qt` | u_θ, azimuthal velocity in the computational frame |
| `qr` | r·u_r, radial velocity times radius |
| `qz` | u_z, axial velocity |

### 2.2 Lab-frame parameters

When `ROTP` = 0, the physical control parameters follow from the input:

| Quantity | Definition | From the input file |
|---|---|---|
| Radius ratio η | r_i/r_o | `RINT/REXT` |
| Aspect ratio Γ | L_z/d | `ALX3D/(REXT−RINT)` |
| Inner Reynolds number Re_i | r_i ω_i d/ν | `VIROTINT·(REXT−RINT)·(1/NU)` |
| Outer Reynolds number Re_o | r_o ω_o d/ν | `VIROTEXT·(REXT−RINT)·(1/NU)` |

At startup the code prints Re_s, R_Ω and the lab-frame Re_i, Re_o, computed from the input
values.

Example: the stationary-inner-cylinder case O2 of Ostilla-Mónico et al. (2016) has
`RINT` = 1, `REXT` = 1.1, `VIROTINT` = 0, `VIROTEXT` = 1.1 and `1/NU` = 2·10⁶. That gives
Re_o = 1.1 × 0.1 × 2·10⁶ = 2.2·10⁵.

### 2.3 Rotating-frame parameters (`IROTFRAME` = 1)

Follow Dubrulle et al. (2005) and Sacco, Verzicco & Ostilla-Mónico (2019). Choose the frame
rotation Ω_rf such that the cylinders move at u_i = +U/2 and u_o = −U/2. Then:

```
Re_s    = U d / ν
R_Ω     = 2 Ω_rf d / U
```

and the equations, in units of d and U, read

```
∂u/∂t + (u·∇)u + R_Ω ẑ × u = −∇p + Re_s⁻¹ ∇²u .
```

With `IROTFRAME` = 1, the code sets the remaining parameters itself. It keeps lengths in
units of r_i and velocities in units of U:

```
VIROTINT = +1/2,  VIROTEXT = −1/2,  1/NU = Re_s/d,  ROTP = R_Ω/d
```

Any values of these four given in the input file are ignored. The time unit is r_i/U, so
one shear time d/U equals d/r_i = (1−η)/η code time units.

**From lab-frame (Re_i, Re_o) to (Re_s, R_Ω).** Use signed Reynolds numbers, with Re_o < 0
for counter-rotation:

```
Re_s = 2 |Re_i − η Re_o| / (1 + η)
R_Ω  = (1 − η)(Re_i + Re_o) / (Re_i − η Re_o)
```

R_Ω is not changed by the mirror θ → −θ. Reference values of R_Ω:

| Regime | R_Ω |
|---|---|
| Pure inner-cylinder rotation | 1 − η |
| Rayleigh line (Re_o = η Re_i, i.e. r_o²ω_o = r_i²ω_i) | 1 |
| Solid-body rotation (ω_o = ω_i, i.e. Re_o = Re_i/η) | ±∞ (no shear: Re_s = 0) |
| Pure outer-cylinder rotation | (η − 1)/η |

**Back to the lab frame:**

```
Re_i = (Re_s/2) (1 + R_Ω η/(1−η))
Re_o = (Re_s/2) (−1 + R_Ω/(1−η))
```

These formulas give Re_o in the coordinate system where the inner wall moves at +U/2. If
the original flow had ω_o > ω_i, the field is the mirror image (θ → −θ) of the original
(see §8.3). Its Re_o then comes out with the opposite sign to the original, with the same
magnitude.

Example (O2, η = 1/1.1):

```
Re_s = 2·0.90909·2.2e5/1.90909 = 209523.8095
R_Ω  = −0.1
```

The `bou.in` block is:

```
 IROTFRAME   RE_S          R_OMEGA
   1         209523.8095   -0.1
```

or, in `input.nml`: `IROTFRAME = 1, RE_S = 209523.8095, R_OMEGA = -0.1`.

This sets `1/NU` = 2095238.095 and `ROTP` = −1.

**Sign convention:** Ω_rf is positive along +ẑ, i.e. in the direction of +θ. The rotating
frame was checked against a lab-frame run at the same parameters. After one time unit the
two velocity fields agreed to 2·10⁻⁵ (relative L2) and the torque to about 5 digits. The
same run with the sign of R_Ω flipped differed at O(1), so the check would catch a sign
error.

### 2.4 Torque and dissipation

The quantities in `torquenu.out` and `dissipnu.out` are normalised by their laminar
(circular Couette) values at the same wall angular velocities. They are therefore the
same in either frame.

The laminar torque per unit length (divided by 2πρ) is:

```
J_lam = 2 r_i² r_o² (ω_i − ω_o) ν / (r_o² − r_i²)
```

## 3. Numerical method and grid

- **Spatial discretisation:** second-order central finite differences on a staggered
  grid. The scheme conserves energy in the inviscid limit (Verzicco & Orlandi 1996).
- **Time integration** (`NSST`): either 3-stage low-storage RK3 (`NSST` = 3) or AB2
  (`NSST` = 1). Nonlinear terms, Coriolis terms and the θ and z viscous terms are
  explicit. The radial viscous terms are implicit (Crank–Nicolson), with one tridiagonal
  solve per (θ, z) column.
- **Pressure:** fractional-step projection at every sub-step. The pressure Poisson
  equation is solved with real FFTs in θ and z and a tridiagonal solve in r.
- **Parallelisation:** 2DECOMP&FFT pencils. The x-pencil holds all radial points; z and θ
  are split over a 2D grid of MPI ranks chosen automatically. OpenMP threads share the
  loops inside each rank.

### 3.1 Grid and staggering

| Direction | Points | Faces | Centres |
|---|---|---|---|
| θ | `NTM` cells | `tc(i) = (i−1)·2π/(LAMB·NTM)` | `tm(i) = (i−½)·2π/(LAMB·NTM)` |
| z | `NZM` cells | `zc(j) = (j−1)·ALX3D/NZM` | `zm(j) = (j−½)·ALX3D/NZM` |
| r | `NRM` cells | `rc(k)`, k = 1…NRM+1, with `rc(1) = RINT`, `rc(NRM+1) = REXT` | `rm(k) = (rc(k)+rc(k+1))/2` |

Each variable lives at a different point:

| Variable | θ | z | r |
|---|---|---|---|
| `qt` | tc (faces) | zm | rm |
| `qr` | tm | zm | rc (faces) |
| `qz` | tm | zc (faces) | rm |
| `pr` | tm | zm | rm |

**Radial stretching** (`ISTR`, `STR3`):

| `ISTR` | Grid |
|---|---|
| 0 | Uniform. |
| 4 | tanh clustering at both walls: `rc = RINT + d·(1 + tanh(STR3·ξ)/tanh(STR3))/2`, with ξ ∈ [−1, 1]. Larger `STR3` clusters more. |
| 6 | Clipped Chebyshev (cosine) distribution. Built from `NR + 2·int(STR3)` Gauss–Chebyshev points, dropping `int(STR3)` points at each end. Larger `STR3` gives a more uniform grid, i.e. weaker clustering. |

The grid is written to `radcor.out` and `cordin_info.h5` (§9.1).

Resolution guidance: the first cell should resolve the viscous sublayer of the more
turbulent wall. A rough target is r⁺ < 1 for the first point and about 10 points within
r⁺ < 10.

**FFT-friendly sizes:** `NTM` and `NZM` should factor into small primes (2, 3, 5).

## 4. Building

You need:

- a Fortran 90 compiler;
- an MPI library;
- **parallel** HDF5, built with Fortran support (provides `h5pfc`);
- FFTW3 (double precision);
- LAPACK and BLAS (or MKL).

Edit the top of the `Makefile`:

```make
# GNU (default)
FC = h5pfc -O3 -cpp -fopenmp
# Intel
#FC = h5pfc -ip -ipo -O3 -fpp -xAVX -qopenmp
LINKS = -llapack -lblas -lfftw3          # or MKL, e.g. -lmkl_intel_lp64 -lmkl_sequential -lmkl_core
```

Then run `make` to produce the executable `boutnp`. `make clean` removes the objects and
modules.

Notes:

- **Real precision:** the code is always double precision, and no compiler flag is needed.
  The kind `dp` is defined in `precision_mod` (`param.F90`). In new code, declare
  `real(dp)` and `complex(dp)`, write constants as `0.5d0`, and convert integers with
  `real(i,dp)`. The old flags (`-fdefault-real-8 -fdefault-double-8`, `-DDOUBLE_PREC`)
  are harmless with GNU.
- **gfortran ≥ 10:** the MPI calls in 2DECOMP need `-fallow-argument-mismatch`.
- **OpenMP:** remove `-fopenmp` / `-qopenmp` for a pure-MPI build. Both builds give
  bit-identical results.
- **Round-off between identical runs:** FFTW times several algorithms at startup
  (`FFTW_PATIENT`) and may pick a different one from run to run, which changes the results
  at round-off level. For strictly reproducible runs, set `FFTW_PATIENT=64`
  (i.e. `FFTW_ESTIMATE`) in `param.F90`.
- **Debugging:** use `-O0 -fcheck=bounds` (GNU) or `-C` (Intel). The interpolation and
  OpenMP fixes were tested with bounds checking.
- **Build order:** the module files `param.o`, `decomp_2d.o` and `decomp_2d_fft.o` are
  built first. If a parallel `make -j` fails, run `make` once serially.

## 5. Running

1. Create a run directory containing `boutnp`, the input file (`input.nml` or `bou.in`)
   and, if you use radial cuts, `rcuts.in`. For a restart, also copy in `continua_*.h5`.
2. Create the output directories. The code does not create them, and an HDF5 write into a
   missing directory aborts the run:

   ```bash
   mkdir -p stats rcuts thcut stave fullff
   ```

3. Launch:

   ```bash
   export OMP_NUM_THREADS=1        # or more for hybrid runs
   mpirun -np 64 ./boutnp > log.out
   ```

**MPI layout:** 2DECOMP chooses a p_row × p_col processor grid automatically. In the
radial (x) pencils, p_row splits z and p_col splits θ. The transposed pencils also split
r, so every rank must get at least one point in each direction it is split along. In
practice, keep p_row and p_col at or below the smallest of `NRM`, `NZM` and `NTM`. Rank
counts that divide the grid sizes evenly give balanced pencils.

**Hybrid runs:** threads are used inside the explicit, implicit, correction and
diagnostic loops. Typical choices are 1–8 threads per rank, with ranks × threads = cores.

**Batch scripts:** `job.sbatch` is a SLURM template. Set `WALLTIMEMAX` (in seconds) below
the queue limit, leaving enough time to write the restart files. At large resolution this
can take minutes (O2 at 768×1024×1024 writes about 19 GB). The code writes restart files
**only on a normal stop** (§8.1), so a job killed by the scheduler loses everything since
the last restart.

**Normal stop:** a normal stop prints one of the messages for codes 333, 334 or 555
(§10) and exits with status 0. An abnormal stop calls `MPI_ABORT` and exits with a
non-zero status. Older versions never called `MPI_FINALIZE`, so they reported a non-zero
status for every stop.

## 6. Input file: `input.nml` or `bou.in`

There are two input formats with the same parameters. If the run directory contains
`input.nml`, the code reads it and ignores `bou.in`; otherwise it reads `bou.in`. The
startup printout says which file was used.

**Namelist, `input.nml`.** This is one Fortran namelist group, `&input … /`. Parameters
are given by name, in any order, and `!` starts a comment:

```fortran
&input
  NTM = 16, NZM = 32, NRM = 64
  TOUT = 2e-2, TMAX = 0.5, WALLTIMEMAX = 500
  ALX3D = 0.2333, REXT = 1.10, ISTR = 6, STR3 = 20.0, LAMB = 20
  VIROTINT = 1.0, VIROTEXT = 0.0, INV_NU = 1.0e3
  DTMAX = 1e-3
/
```

- The names are those of the tables below, except that `1/NU` is called `INV_NU`.
- **Always required:** `NTM`, `NZM`, `NRM`, `TOUT`, `TMAX`, `WALLTIMEMAX`, `ALX3D`,
  `REXT`, `LAMB`, `DTMAX`.
- **Required in some cases:** `STR3` unless `ISTR` = 0; `VIROTINT`, `VIROTEXT` and
  `INV_NU` in the lab frame; `RE_S` and `R_OMEGA` if `IROTFRAME` = 1; `TFRAME2D` or
  `TFRAME3D` if the corresponding output is on.
- **Defaults for the rest:**

  | Parameters | Default |
  |---|---|
  | `NSST`, `IDTV`, `NREAD`, `IRESET` | 3, 1, 0, 0 |
  | `NTST` | 10⁹ (stop on `TMAX` or `WALLTIMEMAX`) |
  | `RINT`, `ISTR` | 1, 6 |
  | `AMPL_PERT`, `FREQ_PERT`, `ROTP` | 0, 1, 0 |
  | `RESID`, `CFLMAX`, `CFLLIM` | 10⁻², 1, 1 |
  | `DTMIN`, `VMAX` | 10⁻⁸, 10³ |
  | `TSTA`, `STAREAD` | 0, 0 |
  | `NOUT_RCUT`, `OUT_THCUT`, `OUT_STWAVE`, `OUT_3DFIELD` | 0 (off) |
  | `MINSTRT`, `MINSTRZ`, `MULTMIN` | 0 (no slip) |
  | `IROTFRAME` | 0 |

- A missing required parameter or a misspelt name stops the run with a message.

`input.nml.example` is the namelist version of the `bou.in` in the repository. To convert
an existing file:

```bash
python3 tools/bou2nml.py bou.in input.nml
```

**Positional file, `bou.in`.** `bou.in` alternates header lines and value lines. The code reads each header line as text
and ignores it; the header must be present but its content is free. Values are
list-directed (separated by spaces, Fortran `read(*)`).

```
 NTM  NZM  NRM  NSST  IDTV    NREAD
 16   32   64   3      1        0
 NTST      TOUT      TMAX     IRESET    WALLTIMEMAX(s)
 250      2e-2      0.5      0         500
 ALX3D    RINT    REXT  ISTR   STR3    LAMB
 0.2333     1.0     1.10    6     20.0    20
 VIROTINT VIROTEXT   AMPL_PERT   FREQ_PERT
  1.0       0.0       0.0         1.0
 1/NU       ROTP    RESID    CFLMAX
 1.0e3      0.0     1.e-2    1.2
 TSTA  STAREAD
 0.0    1
  DTMIN    DTMAX  VMAX     CFLLIM(dt fixed)
  1e-6     1e-3    1e3         1.0
 NOUT_RCUT  OUT_THCUT  OUT_STWAVE   TFRAME2D
   3            1           0          0.05
 OUT_3DFIELD TFRAME3D
   0          0.1
MINSTRT (Nx)      MINSTRZ (Nz)     MULTMIN (Nf)
  0                   0               0
 IROTFRAME   RE_S          R_OMEGA          <- optional block
   0         0.0           0.0
```

### 6.1 Resolution and time scheme

| Name | Meaning |
|---|---|
| `NTM`, `NZM`, `NRM` | Number of cells in θ, z, r. Points are NTM+1, NZM+1, NRM+1. |
| `NSST` | 3 = RK3 (recommended, the only scheme validated here); 1 = AB2. |
| `IDTV` | 1 = variable time step from `CFLMAX`; 0 = fixed `dt = DTMAX`. |
| `NREAD` | 0 = start from the built-in initial condition; 1 = read `continua_*.h5` (§8). |

The built-in initial condition is u_θ = 0 everywhere. Small sinusoidal perturbations are
added to u_r and u_z, with axial wavenumbers 1–4 and amplitude 0.1. The walls are set
impulsively. This initial field is not divergence-free; the first projection removes the
divergence.

### 6.2 Run control

| Name | Meaning |
|---|---|
| `NTST` | Maximum number of time steps. |
| `TOUT` | Interval (in code time) between diagnostic steps. At each one the code writes `vmax.out`, `rms_vel.out` and `torquenu.out`, checks the divergence, accumulates statistics and dumps slices (see below). |
| `TMAX` | Simulated time to run **in this job**. On a restart `TMAX` is added to the restart time. |
| `IRESET` | 1 = rewind the log files and, on a restart, reset the time to 0. 0 = append to the logs and continue the time. |
| `WALLTIMEMAX` | Wall-clock limit in seconds. The run stops normally when it is exceeded. |

The run stops at whichever of `NTST`, `TMAX` and `WALLTIMEMAX` comes first. All three
count as normal stops and write restart files and statistics.

**Diagnostic steps:** a step is a diagnostic step when `mod(time, TOUT) < dt`, plus the
first step. 2D and 3D dumps happen only on diagnostic steps for which also
`mod(time, TFRAME) < dt`. `TFRAME2D` and `TFRAME3D` should therefore be multiples of
`TOUT`. They are also written only once statistics are on (`time > TSTA`); with
`TSTA` beyond the end of the job, no 2D or 3D output is written.

### 6.3 Geometry

| Name | Meaning |
|---|---|
| `ALX3D` | Axial period L_z, in units of r_i. Γ = `ALX3D/(REXT−RINT)`. |
| `RINT` | Inner radius. Leave at 1. |
| `REXT` | Outer radius; η = `RINT/REXT`. |
| `ISTR`, `STR3` | Radial stretching, see §3.1. |
| `LAMB` | Rotational symmetry: the azimuthal domain is 2π/`LAMB`. |

### 6.4 Wall velocities, viscosity, rotation

| Name | Meaning |
|---|---|
| `VIROTINT` | Inner-wall azimuthal velocity u_θ(r_i). |
| `VIROTEXT` | Outer-wall azimuthal velocity u_θ(r_o). |
| `AMPL_PERT`, `FREQ_PERT` | Modulation of the inner wall: u_θ(r_i, t) = `VIROTINT` + `AMPL_PERT`·sin(2π·`FREQ_PERT`·t). `FREQ_PERT` is a frequency in 1/(code time), not an angular frequency. Set `AMPL_PERT` = 0 to switch it off. |
| `1/NU` | Inverse kinematic viscosity. |
| `ROTP` | 2Ω_rf, the Coriolis parameter (§2.1). 0 for a lab-frame run. |

With `IROTFRAME` = 1, the code overrides `VIROTINT`, `VIROTEXT`, `1/NU` and `ROTP`
(§2.3). The modulation is still added to the inner wall.

### 6.5 Safety limits and time step

| Name | Meaning |
|---|---|
| `RESID` | Abort (code 169) if the maximum local divergence exceeds this. |
| `CFLMAX` | Target CFL number when `IDTV` = 1. About 1.2–1.5 is typical for RK3. |
| `DTMIN` | Variable dt: the first two steps use `dt = DTMIN`; the run aborts (code 166) if the CFL-based dt falls below `DTMIN`. |
| `DTMAX` | Variable dt: upper bound on dt. Fixed dt: the time step itself. |
| `VMAX` | Abort (code 266) if any of max\|u_θ\|, max\|r·u_r\|, max\|u_z\| exceeds this, or is NaN. |
| `CFLLIM` | Fixed dt only: abort (code 165) if the CFL exceeds this. |

### 6.6 Statistics

| Name | Meaning |
|---|---|
| `TSTA` | Statistics, dissipation and 2D/3D dumps start once `time > TSTA`. |
| `STAREAD` | 1 = add new samples to the existing `stats/*.h5` files, if `stats/stafield_master.h5` exists. 0 = start the averages afresh. |

### 6.7 Output switches

| Name | Meaning |
|---|---|
| `NOUT_RCUT` | Number of constant-r cuts to write (0–9). Their radii are read from `rcuts.in`. |
| `OUT_THCUT` | 1 = write a constant-θ cut (the first θ plane). |
| `OUT_STWAVE` | 1 = write θ-averaged (r, z) fields. |
| `TFRAME2D` | Interval for the three 2D outputs above. |
| `OUT_3DFIELD`, `TFRAME3D` | 1 = write full 3D snapshots every `TFRAME3D`. |

### 6.8 Slip patterns on the inner cylinder

`MINSTRT`, `MINSTRZ` and `MULTMIN` define stripes of free-slip and no-slip wall on the
inner cylinder (see `SlipBCs.F90`):

- `0 0 0` (the default) means a fully no-slip wall.
- With `MINSTRZ` = 0, `MINSTRT·MULTMIN` azimuthal stripes are no-slip over half their
  width.
- With both non-zero, the stripes are inclined (helical), with slope
  `MINSTRT/MINSTRZ`.

The pattern moves with the inner wall at angular velocity `VIROTINT/RINT`. The torque in
`torquenu.out` sums only the no-slip area but is divided by the full wall area. The outer
cylinder is always no-slip.

### 6.9 Rotating frame (optional)

In `bou.in` this is an optional last block, a header line followed by `IROTFRAME RE_S R_OMEGA`:

- If it is missing, or `IROTFRAME` = 0, the run is a lab-frame run and older
  `bou.in` files work unchanged.
- If `IROTFRAME` = 1, the code uses the rotating-frame formulation of §2.3.
- Any other value stops the run.

## 7. Input file `rcuts.in`

`rcuts.in` holds one header line followed by `NOUT_RCUT` radii, in units of r_i:

```
POSITION OF SLABS
 1.00065   1.025   1.05
```

Each cut is written at the cell centre `rm(k)` with `rm(k−1) < r < rm(k)`, i.e. the first
centre outside the requested radius. A radius at or below `rm(1)`, or exactly on a
centre, falls back to `k = 1`; the code prints a warning when this happens. The chosen
indices are written to `rcuts/rcutslocs.out`.
To select a particular cell k, give any r strictly between `rm(k−1)` and `rm(k)`; take the
values from `radcor.out`.

If `rcuts.in` is missing, the code switches the cuts off and prints a warning.

## 8. Restarts, interpolation and frame conversion

### 8.1 Restart files

On a normal stop the code writes:

| File | Contents |
|---|---|
| `continua_qt.h5`, `continua_qr.h5`, `continua_qz.h5` | Velocity fields, dataset `var` (layout in §9.6). |
| `continua_master.h5` | `nth`, `nz`, `nr`, `time`, `rint`, `rext`, `istr`, `str`, `alx3`, `lamb`, plus `ren`, `romeg`, `virotint`, `virotext`, `irotframe` for provenance. |

The code writes no periodic checkpoints. The files overwrite the previous restart in
place, so keep a copy of the last good restart before resubmitting.

To restart, set `NREAD` = 1:

- `time` is taken from the master file, unless `IRESET` = 1.
- `TMAX` is added to that time.
- The pressure is not stored; the first projection rebuilds it.

### 8.2 Changing the grid

If any of `NTM`, `NZM`, `NRM`, `ISTR` or `STR3` differs from the master file, the restart
is interpolated onto the new grid (`interp.F90`):

- **Method:** trilinear interpolation, using each variable's own staggered positions.
- **Periodic directions:** θ and z wrap periodically.
- **Radius:** each rank reads exactly the slab of old data it needs, so the result does not
  depend on the number of ranks.
- **Resolution ratio:** any ratio works, coarser or finer, and in each direction
  independently.
- **Grid types:** the old grid may use `ISTR` = 0, 4 or 6.
- **Accuracy:** the error is O(h²), as expected for linear interpolation. On a fine
  turbulent field it is far below the turbulent fluctuations. Interpolated fields are not
  exactly divergence-free; the first projection fixes that.

`RINT`, `REXT`, `ALX3D` and `LAMB` must be the same as in the old run. The code does not
check this.

### 8.3 `tools/to_rotframe.py`

This script converts a restart to the rotating frame of §2.3. It needs Python 3 with
`numpy` and `h5py`. It works one θ-plane at a time, so memory use stays small even for
very large fields.

```bash
# restart written by this code version (frame read from continua_master.h5)
python3 tools/to_rotframe.py --src run_lab --dst run_rot

# older restart (continua_q1/q2/q3 = θ/r/z, master without frame info)
python3 tools/to_rotframe.py --src contbak --dst run_rot --old-names \
    --vi 0.0 --vo 1.1 --rotp 0.0 --ren 2.0e6 --istr 6 --str 25.0

# only print the parameters
python3 tools/to_rotframe.py --src run_lab --dst x --dry-run
```

| Option | Meaning |
|---|---|
| `--src`, `--dst` | Source and destination directories. `--dst` receives `continua_qt/qr/qz.h5` and a new `continua_master.h5`. |
| `--old-names` | Source files are `continua_q1/q2/q3.h5` (2016 naming). |
| `--vi`, `--vo`, `--rotp`, `--ren` | Source `VIROTINT`, `VIROTEXT`, `ROTP` and `1/NU`. Defaults are read from the master file. |
| `--istr`, `--str` | Source grid stretching, when the master file lacks them. |
| `--dry-run` | Print the transformation and the `bou.in` block without writing anything. |

**Transformation.** Let V_i, V_o be the source wall velocities. First compute the extra
frame rotation and the new wall-velocity difference:

```
ΔΩ = (V_i + V_o)/(r_i + r_o)
U  = V_i − V_o + ΔΩ (r_o − r_i)
```

With s = sign(U), the fields and time become:

```
qt' = s (qt − ΔΩ r)/|U|,   qr' = qr/|U|,   qz' = qz/|U|,   t' = t |U|
```

If U < 0 (ω_o > ω_i, as in pure outer-cylinder rotation), the field is also mirrored
θ → −θ. That way the inner wall moves at +½, as the code expects. The mirror maps
θ-face index i → (NTM − i) mod NTM and θ-centre index i → NTM − 1 − i (0-based).

The script prints the `IROTFRAME RE_S R_OMEGA` block to paste into `bou.in`. The grid is
unchanged, so no interpolation happens at the restart.

Statistics, slices and logs from the converted run are in rotating-frame units. To get
lab-frame values, add ΔΩ·r back to u_θ (and undo the mirror) and multiply velocities by
|U|.

## 9. Output

All files are written by rank 0 unless noted.

**File names:** times in file names are `itime = nint(1000·time)`, as 8 digits, so
`slab1vt_00012500.h5` is t = 12.5. From t = 100 000 on, the field just becomes wider
(`qt_100000050.h5`). A dump never overwrites an earlier file. If the name is taken, `_1`,
`_2`, … is appended (`qt_00012500_1.h5`). That happens after a restart with `IRESET = 1`,
which resets the clock, or for frames less than 0.001 apart. Read the exact time from the
file (`ms_*.h5` for 3D snapshots), not from the name.

### 9.1 Grid

| File | Contents |
|---|---|
| `radcor.out` | Columns k, rc(k), rm(k), g2rc(k), g2rm(k). The last two are the local stretching factors dr·NRM. |
| `cordin_info.h5` | Datasets `rm`, `rc`, `tm`, `zm`. |

### 9.2 Time series (ASCII, one line per diagnostic step)

| File | Columns |
|---|---|
| `vmax.out` | t, max\|u_θ\|, max\|r·u_r\|, max\|u_z\| |
| `rms_vel.out` | t, ⟨u_θ²⟩, ⟨u_r²⟩, ⟨u_z²⟩. Volume-averaged **mean squares**, not rms; take the square root yourself. They include the mean flow. |
| `torquenu.out` | t, Nu_ω at the inner cylinder, Nu_ω at the outer cylinder. Torque over laminar torque, §2.4. The wall shear is the one-sided difference of u_θ/r between the wall and the first cell centre, with r³ at their midpoint. This is exact for a linear viscous sublayer and accurate to O(Δr²) for the laminar profile. Statistically stationary flow has equal means at both walls. |
| `dissipnu.out` | t, volume-averaged dissipation 2ν⟨S:S⟩ over its laminar value. Written only when `time > TSTA`. In a converged, well-resolved run its mean equals Nu_ω. |

The logs are appended to unless `IRESET` = 1.

`wnus.sh` prints the means of `torquenu.out` and `dissipnu.out` over the second half and
over the whole file. `wrms.sh` does the same for `rms_vel.out`. It also reads
`rms_vel_axi.out` and `rms_vel_rnl.out`, which this version of the code does not write.

### 9.3 Statistics (`stats/`)

Statistics start once `time > TSTA` and accumulate one sample per diagnostic step. Each
sample is an average over θ, so the files hold 2D (r, z) fields. Average over z yourself
in post-processing.

The files contain **sums over samples**. Divide by `averaging_time`, which is the number
of samples, not a time, to get means:

| File / dataset | Accumulated quantity |
|---|---|
| `vt_mean`, `vr_mean`, `vz_mean` | ⟨u_θ⟩, ⟨u_r⟩, ⟨u_z⟩ |
| `vt_rms`, `vr_rms`, `vz_rms` | ⟨u_θ²⟩, ⟨u_r²⟩, ⟨u_z²⟩ (second moments: rms = √(m₂ − m₁²)) |
| `wt_mean`, `wr_mean`, `wz_mean`, `wt_rms`, … | Vorticity components and their second moments |
| `pr_mean`, `pr_rms` | Pressure and its second moment |
| `vtvr_mean`, `vrvz_mean`, `vtvz_mean` | ⟨u_θu_r⟩, ⟨u_ru_z⟩, ⟨u_θu_z⟩ with every factor interpolated to the cell centre |
| `disste` | Local dissipation ν\|∇u\|² (θ-averaged) |
| `stafield_master.h5` | `averaging_time` (number of samples), `R_cordin` (= rm), `Th_cordin`, `Z_cordin`, `Reynolds Number` (= 1/NU), `R_Omega` (R_Ω in the frame where the walls move at ±U/2, also for lab-frame runs), `ROTP` (= 2Ω_rf, code units). Files written before December 2026 hold `ROTP` under the name `R_Omega`. |

Each statistics file holds one dataset with the same name as the file. Its shape in h5py
is (NZM, NRM). The radial index runs over rm for vt, vz and pr, and over rc(1…NRM) for vr.

Example (Python):

```python
import h5py, numpy as np
N  = h5py.File('stats/stafield_master.h5')['averaging_time'][()]
r  = h5py.File('stats/stafield_master.h5')['R_cordin'][()]
ut = h5py.File('stats/vt_mean.h5')['vt_mean'][()] / N       # (nzm, nrm)
u2 = h5py.File('stats/vt_rms.h5')['vt_rms'][()] / N
ut_prof  = ut.mean(axis=0)                                 # axial average
ut_rms   = np.sqrt((u2 - ut**2).mean(axis=0))              # within-(r,z) fluctuations
omega    = ut_prof / r                                     # angular velocity profile
```

Because `ut_rms` above is computed in each (r, z) cell before the axial average, it
excludes the Taylor-roll contribution. For the total fluctuation about the axially
averaged mean, use `np.sqrt(u2.mean(0) - ut.mean(0)**2)`.

Statistics are written only on a normal stop. With `STAREAD` = 1 they are added to the
existing files, and `averaging_time` is summed too.

### 9.4 2D slices

| Directory / file | Contents |
|---|---|
| `rcuts/slab{m}vt_{itime}.h5`, `…vr_…`, `…vz_…` | Constant-r cut number m (1–9) at `rm(kslab(m))`. Datasets `vt`, `vr`, `vz`, each with h5py shape (NTM, NZM). `vt` sits at (tc, zm), `vr` = u_r interpolated to the cell centre (tm, zm), `vz` at (tm, zc). Indices are in `rcuts/rcutslocs.out`. |
| `thcut/slab{vt,vr,vz}_{itime}.h5` | Constant-θ cut at the first θ plane, h5py shape (NZM, NRM), datasets `vt`, `vr`, `vz`: u_θ at (tc(1), zm, rm), u_r interpolated to the cell centre (tm(1), zm, rm), u_z at (tm(1), zc, rm). |
| `stave/slab{vt,vr,vz}_ax_{itime}.h5` | θ-averaged fields, shape (NZM, NRM), datasets `vt`, `vr`, `vz`. |

### 9.5 3D snapshots (`fullff/`)

- `qt_{itime}.h5`, `qr_{itime}.h5` and `qz_{itime}.h5` hold the fields in the same layout
  as the restart files.
- `ms_{itime}.h5` holds `time`, `rint`, `rext`, `istr`, `str`, `alx3` and `lamb`.

To write snapshots, set in `bou.in`:

```
 OUT_3DFIELD TFRAME3D
   1          0.5
```

(`OUT_3DFIELD = 1, TFRAME3D = 0.5` in `input.nml`)

and keep `TSTA` below the times you want, since snapshots are only written while
statistics are on. `TFRAME3D` must be a multiple of `TOUT`. The directory `fullff/` must
exist.

Each snapshot is the size of a restart: 3 × 8·NTM·NZM·(NRM+1) bytes. That is about 19 GB
for O2 and about 175 GB for I2.

A snapshot can also be used as a restart. Copy it to `continua_{qt,qr,qz}.h5` and build a
`continua_master.h5` from `ms_*.h5` with `nth = NTM+1`, `nz = NZM+1`, `nr = NRM+1`.

### 9.6 Layout of 3D fields

Fortran writes `var(nr, nzm, nthm)` with r the fastest index, so h5py and NumPy see shape
**(NTM, NZM, NRM+1)**:

```python
qt = h5py.File('continua_qt.h5')['var'][()]    # qt[i, j, k]
```

| Array | θ (index i) | z (index j) | r (index k) |
|---|---|---|---|
| `qt[i,j,k]` | tc(i) | zm(j) | rm(k), k < NRM |
| `qr[i,j,k]` | tm(i) | zm(j) | rc(k), k ≤ NRM; holds r·u_r, zero at both walls |
| `qz[i,j,k]` | tm(i) | zc(j) | rm(k), k < NRM |

Indices are 0-based. For `qt` and `qz` the last radial entry (k = NRM) is not a physical
point.

## 10. Exit codes and troubleshooting

| Code | Message | Meaning | Restart and statistics written? |
|---|---|---|---|
| 333 | `time greater than tmax` | Reached `TMAX`. | yes |
| 334 | `walltime greater than walltimemax` | Reached `WALLTIMEMAX`. | yes |
| 555 | `Maximum number of timesteps reached` | Reached `NTST`. | yes |
| 165 | `cfl too large` | Fixed dt: CFL > `CFLLIM`. | no |
| 166 | `dt too small` | Variable dt below `DTMIN`. | no |
| 169 | `too large local residue for mass conservation` | Divergence > `RESID`; the location is printed. | no |
| 266 | `velocities diverged` | Velocities exceed `VMAX`. | no |

Common problems:

- **Crash at the first output:** a missing output directory (§5).
- **Code 166 or 266 shortly after a restart at higher Re or on a coarser grid:** lower
  `CFLMAX` or `DTMAX`, or ramp up the Reynolds number gradually.
- **Code 169 with a new stretching:** the radial grid is too strongly stretched for the
  pressure solver. Reduce the clustering, i.e. use a larger `STR3` for `ISTR` = 6.
- **Restart starts at the wrong time:** `IRESET` = 1 resets the time to 0. Use 0 to
  continue.

## 11. Change log and known issues

### 11.1 Changes since the first upload

1. **OpenMP.** Three bugs are fixed:
   - `ImplicitAndUpdateQZ` declared `udxz` and `ocylsl` as `PRIVATE`. They were
     uninitialised inside the parallel region, so runs diverged at the first step even
     with one thread.
   - `SolveImpEqnUpdate_QT` and `SolveImpEqnUpdate_QZ` shared the per-column tridiagonal
     work arrays between threads (a data race).
   - `ren` was missing from a `DEFAULT(NONE)` list, so the code did not compile with
     OpenMP.

   Results are now bit-identical for 1×4, 3×2 and 6×1 (threads × ranks) and for MPI-only
   runs.
2. **Outer-wall axial velocity.** The interior loop of `ImplicitAndUpdateQZ` ran up to
   `NRM`. At the outer-wall cell it therefore used the current instead of the previous
   Runge–Kutta explicit term. The effect is about 10⁻⁶ relative, well below the
   time-stepping error.
3. **Fixed time step.** With `IDTV` = 0 the code never set `dt`, so it stayed 0 and the run
   never advanced. Now `dt = DTMAX`, and the run stops if CFL > `CFLLIM`.
4. **Restart interpolation rewritten.** The old routine had five problems:
   - it used only the lower radial node, so there was no radial interpolation;
   - it swapped the qr/qz staggering;
   - it filled pencil edges and periodic halos by extrapolation, so results depended on
     the number of ranks (errors of 3–15 %);
   - it mis-sized index ranges through integer division;
   - it read out of bounds when coarsening by 2.

   The new routine is described in §8.2. The `ISTR` = 0 grid formula was also corrected,
   and `ISTR` = 4 is now supported when interpolating.
5. **Rotating-frame formulation:** `IROTFRAME`, `tools/to_rotframe.py`, frame information
   in `continua_master.h5`, and Re_s/R_Ω/Re_i/Re_o in the startup printout.

6. **Audit fixes, numerics.** These change the computed flow:
   - **`CorrectPressure`, coefficient:** the pressure update p ← p + φ − b∇²φ used
     b = β instead of α·β, the coefficient of the implicit operator of the sub-step. On
     stretched grids (`ISTR` = 4, 6) this made a divergence-free 2Δz checkerboard of u_z
     grow in the wall cells. It is strongest at low Re and large dt. In a Taylor-vortex
     test (Re_i = 400, 8×32×64) it reached amplitude 0.3–5, against a physical u_z of
     about 0.01; on a uniform grid it was absent. The O2 restart files of 2016 show no
     trace of it.
   - **`CorrectPressure`, stencil:** the radial part of ∇²φ used `apph` for both
     neighbours, including a spurious term at the inner wall.
   - **qr implicit solve:** it used a different discretisation of the radial viscous
     operator (`ap2j`…) than the explicit part (`ap2je`…). It now uses the explicit one.
   - **Pressure zero mode:** the singular (0,0) Fourier mode of the Poisson equation is
     pinned instead of relying on a round-off pivot.
   - **QT/QZ solves at free-slip patches:** the matrix row and the right-hand side were
     scaled by different factors, and the QT inner row used the no-slip off-diagonal.
   - **Outer-wall free-slip coefficients** are now defined (they were written into the
     inner-wall slot and overwritten).
   - **Inner-wall modulation:** `AMPL_PERT` is evaluated at every Runge–Kutta sub-step,
     with the Crank–Nicolson boundary increment over that sub-step.
   - **Slip patterns (`SlipBCs`):** an integer division by zero (crash) when only one of
     `MINSTRT`, `MINSTRZ` is non-zero, and out-of-range indices when the inner wall
     moves towards −θ.
7. **Audit fixes, diagnostics.** These change the outputs only:
   - **Torque (`torquenu.out`):** the wall shear was taken between the wall and the
     average of the first two cells, with r³ at rc(2). On `ISTR` = 6 grids that
     overestimates Nu_ω by about 1–2% at any resolution: +2.2% at NRM = 64, +1.0% at
     NRM = 1024, measured on the exact laminar profile. It now uses the wall and the
     first cell centre, with r³ at their midpoint: an error below 10⁻⁷ for the laminar
     profile, and exact in a linear sublayer. **Torques from earlier versions are
     biased high by about 1%.**
   - **Dissipation (`dissipnu.out`, `disste`):** `g2rmm(nrm)` used the undefined
     `rm(nr)`, so radial derivatives in the outer cell were wrong. e12 lacked a 1/r. e22
     and the θ, z diagonal terms were not centred on the cell. All strain components are
     now cell-centred, and the trace equals the discrete divergence. In the
     Taylor-vortex test the torques and dissipation now agree to 0.6% (2.679, 2.678,
     2.662). The old code gave 2.91, 3.13 and 27.8.
   - **Vorticity:** the axial vorticity lacked the 1/r in (1/r)∂u_r/∂θ. The outer-cell
     radial derivatives are also fixed, via `g2rmm`.
   - **Statistics:** `vtvz_mean` used `qr` instead of `qz`. `vtvr_mean` and `vrvz_mean`
     used the wrong u_r in the outer cell.
   - **`thcut/`:** the u_r cut overwrote the u_θ cut, because both used the same file
     name.
   - **Log files:** `vmax.out`, `rms_vel.out` and `torquenu.out` used the format
     `e14.6`, which drops the exponent letter below 10⁻⁹⁹ (e.g. `0.17-279`). They now use
     `es16.8e3`.
8. **Output file names.** Snapshots and slices no longer overwrite earlier files: names
   that already exist get `_1`, `_2`, …, and times ≥ 10⁵ widen the name instead of
   overflowing it. The HDF5 wrappers took file names as `character*30`, which silently cut
   longer names; they now accept any length.
9. **Audit fixes, robustness.**
   - `MPI_FINALIZE` was never called, so every normal stop was reported as an abnormal
     termination.
   - The velocity check (266) now triggers on any component. All stop checks catch NaN.
   - An unsupported `ISTR` stops the run instead of leaving the grid at zero.
   - Only rank 0 writes `rcuts/rcutslocs.out`, and it warns about radii outside the
     grid.
   - `CloseLogs` now closes the right unit, and the startup printout labels Γ correctly.

10. **Near-wall derivatives, `R_Omega` and MPI reductions.** These change the outputs only:
    - **Vorticity and dissipation in the wall cells:** ∂(u_θ/r)/∂r and ∂u_z/∂r in the first
      and last cells were differences between the first two cell centres. They now use the
      wall value too, with a second-order three-point formula. On free-slip patches they
      use zero wall shear instead (`WallGradients` in `CalcVorticity.F90`). For a known
      profile at NRM = 64, the wall-cell error drops from 0.8% to 10⁻⁸ in ω_θ, from 0.04%
      to 10⁻⁶ in ω_z, and from 0.5% to 10⁻⁶ in the dissipation. In the Taylor-vortex test
      Nu_diss changes from 2.6621 to 2.6630.
    - **`R_Omega` in `stafield_master.h5`** is now R_Ω. The code parameter is stored
      separately as `ROTP`.
    - **MPI reductions:** `MpiSumRealScalar`, `MpiMaxRealScalar`, `MpiMinRealScalar` and
      `MpiSumReal1D` return the result on every rank, not only on rank 0.

11. **Double precision without compiler flags.** All variables, constants and conversions are
    explicitly double, and 2DECOMP is always built in double. With fixed FFTW plans the
    output is bit-identical to that of the previous version built with the flags.
12. **Namelist input.** `input.nml` is an alternative to `bou.in` (§6), and
    `tools/bou2nml.py` converts `bou.in` to it. `bou.in` files work unchanged. An invalid
    `ISTR` or `IROTFRAME` now stops the run with a non-zero exit status.

Validation of the current version:

- **Time accuracy:** second-order convergence in dt from a divergence-free state.
- **Energy balance:** the torque at both walls agrees with the dissipation.
- **OpenMP:** bit-identical across layouts.
- **Rotating frame:** agrees with the lab frame (2·10⁻⁵ in the fields, 5 digits in
  Nu).
- **Debug build:** bounds checks and floating-point traps pass with every output, slip
  stripes, helical stripes and wall modulation switched on.

### 11.2 Known limitations

- **No periodic checkpoints:** an abnormal stop or a killed job writes no restart and no
  statistics.
- **Initial condition:** the built-in initial condition is not divergence-free. The
  first steps after it were observed to be only first-order accurate in time; runs from a
  divergence-free state are
  second-order.
- **AB2 (`NSST` = 1):** the first step of a run or restart uses a zero previous
  right-hand side. Only RK3 has been validated.
