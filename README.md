# Taylor–Couette code

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25529461.svg)](https://doi.org/10.5281/zenodo.25529461)

A Fortran 90 + MPI/OpenMP direct numerical simulation (DNS) code for Taylor–Couette flow, the flow between two
independently rotating coaxial cylinders. It is derived from AFiD.

## What it solves

- **Domain:** the gap between two cylinders, axially periodic, with an imposed azimuthal rotational
  symmetry (`lamb`).
- **Equations:** incompressible Navier–Stokes, in one of two frames:
  - **Lab frame:** set the inner and outer wall velocities directly.
  - **Rotating frame (Re_s, R_Ω):** the frame of Dubrulle et al. (2005), as used in Sacco, Verzicco &
    Ostilla-Mónico (2019). The cylinders move at ±U/2 and the mean rotation enters as a Coriolis
    force.
- **Boundary conditions:** no-slip cylinders. Optionally, a time-periodic modulation of the inner-wall
  velocity, and stripes of free slip on the inner cylinder.
- **Discretisation:** second-order energy-conserving finite differences on a staggered cylindrical grid,
  with the radial velocity stored as r·u_r; low-storage RK3 or Adams–Bashforth with implicit radial
  viscous terms; pressure correction with FFTs in θ and z and a tridiagonal solve in r.
- **Parallelisation:** 2DECOMP&FFT pencils with MPI, plus OpenMP threads.

**Full documentation:** [docs/MANUAL.md](docs/MANUAL.md). It covers the equations and units, the grid,
every input parameter, restarts, the output files and their layout, and troubleshooting.

## Building

You need an MPI Fortran compiler with parallel HDF5 (the `h5pfc` wrapper), FFTW3, and LAPACK/BLAS.

```bash
make          # builds ./boutnp
```

The Makefile is set up for gfortran, with lines for the Intel compiler, MKL and a debugging build. All
reals are double precision in the source, so flags such as `-r8` are not needed. OpenMP
is on by default; set `OMP_NUM_THREADS`.

## Running

```bash
mkdir -p stats rcuts thcut stave fullff    # the code does not create them
mpirun -np 4 ./boutnp         # in a directory with input.nml
```

The run parameters are in `input.nml`, a Fortran namelist. Anything left out keeps its default, and a
misspelt name stops the run with a message. The repository's `input.nml` is a commented example. A
minimal one:

```fortran
&grid      nth = 16, nr = 64, nz = 32, rext = 1.1, height = 0.2333, lamb = 20,
           istr_r = 6, str_r = 20.0 /
&timestep  dt = 1.0e-6, dtmax = 1.0e-3, tmax = 0.5, tout = 0.02 /
&physics   inv_nu = 1.0e3 /
&walls     v_inner = 1.0 /
```

`walltimemax` is in hours. The code writes the values it used to `input_used.nml`; renaming that file
to `input.nml` repeats the run. Old `bou.in` files
still work when there is no `input.nml`; their wall-time limit is in seconds. `tools/bou2nml.py`
converts them. The manual, §6, lists every parameter.

The example is a small lab-frame test: inner cylinder rotating, η = 0.909, Re_i = 100. It stops after 250
steps, which take seconds on a laptop.

For the rotating frame, set for example

```fortran
&physics   irotframe = 1, re_s = 209523.8095, r_omega = -0.1 /
```

which is pure outer-cylinder rotation at Re_o = 2.2·10⁵ and η = 0.909. The wall velocities, `inv_nu` and
`rotp` are then set by the code. The manual, §2.3, has the conversion between (Re_i, Re_o) and
(Re_s, R_Ω). `tools/to_rotframe.py` converts a restart between frames.

## Output

| file | contents |
|---|---|
| `torquenu.out` | torque at both cylinders over the laminar torque |
| `dissipnu.out` | dissipation over its laminar value |
| `vmax.out`, `rms_vel.out` | maximum and mean-square velocities |
| `stats/` | θ-averaged statistics on the (r, z) plane |
| `rcuts/`, `thcut/`, `stave/` | cuts at constant r and θ, and θ averages |
| `fullff/` | 3D snapshots |
| `continua_*.h5` | restart files, written at the end of a run |

`wnus.sh` and `wrms.sh` print averages of the log files.

## Notes

- **The names in `input.nml` and the unit of `walltimemax` (now hours) are new in version 1.1.0.** The
  manual, §7, lists the old and new names.
- Restart files are only written when a run ends normally, so set `walltimemax` below the limit of the
  queue.
- A restart can be interpolated onto a new grid.

## Repository layout

| Path | Contents |
|---|---|
| `main.F90` | Main program: setup, time loop, output scheduling, exit codes |
| `ReadInputFile.F90`, `param.F90` | Input parsing and global variables |
| `CreateGrid.F90`, `SlipBCs.F90` | Grid, metrics, wall boundary patterns |
| `TimeMarcher.F90`, `ExplicitTerms*.F90`, `ImplicitAndUpdate*.F90`, `SolveImpEqnUpdate_*.F90` | Time integration |
| `SolvePressureCorrection.F90`, `InitPressureSolver.F90`, `CorrectVelocity.F90`, `CorrectPressure.F90` | Pressure projection |
| `Calc*.F90` | Diagnostics: CFL, divergence, torque, dissipation, statistics |
| `Dump*.F90`, `Write*.F90`, `StatRoutines.F90` | Output |
| `ReadFlowField.F90`, `HdfReadContinua.F90`, `interp.F90` | Restart, including interpolation to a new grid |
| `decomp_2d*.f90`, `transpose_*.f90`, `halo*.f90`, `alloc.f90`, `factor.f90`, `fft_common.f90` | 2DECOMP&FFT library |
| `tools/to_rotframe.py` | Converts a restart to the rotating frame |
| `tools/bou2nml.py` | Converts `bou.in` and `rcuts.in` to `input.nml` |
| `wnus.sh`, `wrms.sh` | Quick averages of the log files |
| `input.nml`, `job.sbatch` | Example input and a batch script |
| `legacy/` | The same example in the old input format |

## Changes with respect to the first upload

- Rotating-frame (Re_s, R_Ω) formulation and `tools/to_rotframe.py`.
- OpenMP fixed. The run used to diverge at the first step even with one thread; there was
  also a data race in the implicit solves. The fields of hybrid and MPI-only runs are now
  identical.
- Restart interpolation rewritten. It is now correct, independent of the number of MPI
  ranks, and works for any resolution ratio.
- Fixed time step (`idtv = 0`) works.
- Corrected an off-by-one Runge–Kutta term at the outer wall in the axial-velocity update
  (effect around 10⁻⁶).
- **Full code audit.**
  - Fixed a numerical instability in the pressure update. A 2Δz checkerboard of u_z grew
    in the wall cells on stretched grids; it is absent from the 2016 O2 data.
  - Fixed boundary handling in the implicit solves.
  - **The wall torque was biased about 1% high on stretched grids.** It is now accurate,
    and the torque at both walls agrees with the dissipation.
  - Fixed the dissipation, vorticity and statistics diagnostics, the θ-cut output, the
    log number format and `MPI_FINALIZE`.
- Double precision is set in the source instead of by compiler flags.
- Input as a namelist, `input.nml`, instead of `bou.in` and `rcuts.in`.

Details are in the manual, §11.

## License and citation

This code is released under the MIT License (see [LICENSE](LICENSE)). It derives from AFiD,
which is in the public domain. The 2DECOMP&FFT files keep their own copyright and terms and are not
covered by the MIT License; see [NOTICE.md](NOTICE.md).

If you use it, please cite the version you ran. Each GitHub release is archived on Zenodo with its own
DOI; the DOI [10.5281/zenodo.25529461](https://doi.org/10.5281/zenodo.25529461) always resolves to the latest version, and
[CITATION.cff](CITATION.cff) (the "Cite this repository" button on GitHub) gives the citation. Please
also cite the method papers:

- R. Verzicco and P. Orlandi, "A finite-difference scheme for three-dimensional incompressible flows in cylindrical coordinates", *J. Comput. Phys.* 123, 402–414 (1996), doi:10.1006/jcph.1996.0033
- E. P. van der Poel, R. Ostilla-Mónico, J. Donners and R. Verzicco, "A pencil distributed finite difference code for strongly turbulent wall-bounded flows", *Computers & Fluids* 116, 10–16 (2015), doi:10.1016/j.compfluid.2015.04.007

and, where relevant:

- B. Dubrulle et al., *Phys. Fluids* **17**, 095103 (2005). The (Re_s, R_Ω) parameterisation.
- F. Sacco, R. Verzicco & R. Ostilla-Mónico, *J. Fluid Mech.* **870**, 970 (2019). The
  rotating-frame convention used here.
- R. Ostilla-Mónico, R. Verzicco & D. Lohse, *J. Fluid Mech.* **799**, R1 (2016).
  Turbulent TC flow with a stationary inner cylinder.
