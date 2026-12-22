# Notice

## Origin

This code derives from AFiD (https://github.com/PhysicsofFluids/AFiD), developed by
the University of Twente, SURFsara and the University of Rome "Tor Vergata"
(authors: E. P. van der Poel, J. Donners, R. J. A. M. Stevens, R. Verzicco,
R. Ostilla-Mónico, V. Spandan). The original AFiD files outside 2DECOMP&FFT
were released into the public domain (Unlicense). This repository's changes and
additions are released under the MIT licence in `LICENSE`.

If you use this code, please cite:

- E. P. van der Poel, R. Ostilla-Mónico, J. Donners & R. Verzicco, Comput. Fluids
  116, 10 (2015).
- R. Verzicco & P. Orlandi, J. Comput. Phys. 123, 402 (1996).

## Third-party code: 2DECOMP&FFT

The files `decomp_2d.f90`, `decomp_2d_fft.f90`, `fft_common.f90`, `halo.f90`,
`halo_common.f90`, `alloc.f90`, `factor.f90` and `transpose_*.f90` that carry the
header

    This is part of the 2DECOMP&FFT library ...
    Copyright (C) 2009-2012 Ning Li, the Numerical Algorithms Group (NAG)

are part of the 2DECOMP&FFT library and keep their own copyright and terms.
They are NOT covered by the MIT licence above. Keep their headers intact when
redistributing. See http://www.2decomp.org for the library's terms.
