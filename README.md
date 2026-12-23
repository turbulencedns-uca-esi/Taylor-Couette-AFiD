# Taylor-Couette-AFiD

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25529461.svg)](https://doi.org/10.5281/zenodo.25529461)

A finite-difference DNS code for incompressible Taylor–Couette flow (the flow between two
independently rotating coaxial cylinders), with AFiD routine names and parallelisation.

- Second-order energy-conserving finite differences on a staggered cylindrical grid
  (Verzicco & Orlandi, J. Comput. Phys. 123, 1996). The radial velocity is stored as
  `qr = r·u_r`.
- Third-order low-storage Runge–Kutta (or second-order Adams–Bashforth) time stepping. The
  radial viscous terms are implicit (Crank–Nicolson); everything else is explicit.
- Fractional-step pressure correction. The Poisson equation uses FFTs in θ and z and a
  tridiagonal solve in r.
- Hybrid MPI + OpenMP. MPI uses 2DECOMP&FFT pencils (van der Poel et al., Comput. Fluids
  116, 2015); I/O is parallel HDF5.
- Axially periodic domain with an imposed azimuthal rotational symmetry (`LAMB`), and
  wall-clustered radial grids.
- Two formulations:
  - **Lab frame:** set the inner and outer wall velocities directly.
  - **Rotating frame (Re_s, R_Ω):** the frame of Dubrulle et al. (2005), as used in Sacco,
    Verzicco & Ostilla-Mónico (JFM 870, 2019). The cylinders move at ±U/2 and the mean
    rotation enters as a Coriolis force.
- Optional extras: a time-periodic modulation of the inner-cylinder velocity, and
  free-slip/no-slip stripe patterns on the inner cylinder.
- Restart files can be interpolated onto a new grid. `tools/to_rotframe.py` converts a
  restart between frames.

**Full documentation:** [docs/MANUAL.md](docs/MANUAL.md). It covers the equations and units,
every input parameter, the output files and their layout, restarts, frame conversion,
error codes and known issues.

## Quick start

Requirements: a Fortran compiler with MPI, parallel HDF5 (the `h5pfc` wrapper), FFTW3,
LAPACK/BLAS, and optionally OpenMP.

```bash
make                      # builds ./boutnp (edit FC/LINKS in the Makefile first)
mkdir -p stats rcuts thcut stave fullff
mpirun -np 4 ./boutnp     # reads input.nml or bou.in (and rcuts.in)
```

The code is always double precision; no compiler flag is needed for that. With
gfortran ≥ 10, add `-fallow-argument-mismatch` to `FC`. For hybrid runs set
`OMP_NUM_THREADS`.

The input can be a Fortran namelist, `input.nml`, or the older positional `bou.in`. If both
exist, `input.nml` is used. `input.nml.example` is a template, and
`python3 tools/bou2nml.py bou.in input.nml` converts an existing `bou.in`.

The `bou.in` in this repository is a small lab-frame test case: inner cylinder rotating,
η = 0.909, Re_i = 100, 16×32×64 points. It stops after `NTST` = 250 steps, which takes
seconds on a laptop. `torquenu.out` holds the torque at both cylinders, normalised by the laminar torque.

To run in the rotating frame, append this block to `bou.in`:

```
 IROTFRAME   RE_S          R_OMEGA
   1         209523.8095   -0.1
```

or set `IROTFRAME = 1, RE_S = 209523.8095, R_OMEGA = -0.1` in `input.nml`.

The example values are pure outer-cylinder rotation at Re_o = 2.2·10⁵ and η = 0.909.
With these settings, the code ignores the wall-velocity, `1/NU` and `ROTP` values in the
file. See the manual, §2.3, for the conversion between (Re_i, Re_o) and
(Re_s, R_Ω).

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
| `tools/bou2nml.py` | Converts `bou.in` to `input.nml` |
| `wnus.sh`, `wrms.sh` | Quick averages of the log files |
| `bou.in`, `input.nml.example`, `rcuts.in`, `job.sbatch` | Example input and a batch script |

## Changes with respect to the first upload

- Rotating-frame (Re_s, R_Ω) formulation and `tools/to_rotframe.py`.
- OpenMP fixed. The run used to diverge at the first step even with one thread; there was
  also a data race in the implicit solves. Hybrid runs are now bit-identical to MPI-only
  runs.
- Restart interpolation rewritten. It is now correct, independent of the number of MPI
  ranks, and works for any resolution ratio.
- Fixed time step (`IDTV = 0`) works.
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

- Double precision is set in the source instead of by compiler flags, and the input can be a
  namelist (`input.nml`) instead of `bou.in`.

Details are in the manual, §11.

## Licence

The code is released under the MIT licence (see [LICENSE](LICENSE)). It derives from the public-domain
AFiD code; see [NOTICE.md](NOTICE.md) for the origin, the citations requested and the
2DECOMP&FFT files, which keep their own copyright and terms and are not covered by the MIT licence.

To cite the code, use [CITATION.cff](CITATION.cff) (the "Cite this repository" button on GitHub) with
the version you ran; each GitHub release is archived on Zenodo with its own DOI (all versions: [10.5281/zenodo.25529461](https://doi.org/10.5281/zenodo.25529461)). Please also cite the papers
in NOTICE.md and, where relevant, those under References.

## References

- R. Verzicco & P. Orlandi, *J. Comput. Phys.* **123**, 402 (1996). The numerical scheme.
- E. P. van der Poel, R. Ostilla-Mónico, J. Donners & R. Verzicco, *Comput. Fluids* **116**,
  10 (2015). The AFiD parallel framework.
- B. Dubrulle et al., *Phys. Fluids* **17**, 095103 (2005). The (Re_s, R_Ω) parameterisation.
- F. Sacco, R. Verzicco & R. Ostilla-Mónico, *J. Fluid Mech.* **870**, 970 (2019). The
  rotating-frame convention used here.
- R. Ostilla-Mónico, R. Verzicco & D. Lohse, *J. Fluid Mech.* **799**, R1 (2016).
  Turbulent TC flow with a stationary inner cylinder.
