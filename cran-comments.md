## Test environments
* local macOS 27.3 (arm64), R 4.6.1: `R CMD check --as-cran` on the tarball made by `tools/build_cran.sh`
* Not yet run on win-builder, Linux or other macOS versions for 0.3.0 (to be added before submission)

## R CMD check results
0 errors | 0 warnings | 2 notes (local macOS run)

* "New submission" (CRAN incoming feasibility).
* "Skipping checking HTML validation: 'tidy' doesn't look like recent enough HTML Tidy": the local machine's HTML Tidy
  is too old; not a package issue.

## Bundled third-party code (new in 0.3.0)
The package bundles the following (changes to the upstream sources are listed in the respective directories):
* FFTW 3.3.8 (scalar double-precision subset), `src/numerics/fftw/`. Copyright Matteo Frigo and the Massachusetts
  Institute of Technology; distributed under the GNU GPL version 2 or later, which is compatible with this package's
  GPL (>= 3). `COPYING`, `COPYRIGHT` and `AUTHORS` are kept there, the notice stays in each file and the changes are listed in
  `PATCHES`. The authors are listed in `Authors@R` (role cph). It replaces pocketfft so that FFTs follow the library MATLAB
  uses.
* fdlibm 5.3, `src/numerics/fdlibm/`, and `s_erf.c` from netlib (same origin and notice). Copyright (C) 1993 Sun
  Microsystems, Inc.; the permissive Sun notice (permission to use, copy, modify and distribute freely, provided the notice is
  preserved) is kept in each file. Sun Microsystems, Inc. is listed in `Authors@R`
  (role cph).
* The licences are summarised in `inst/COPYRIGHTS`.

## System calls specific to macOS
On macOS the package loads the system Accelerate framework at run time (`dlopen` with `RTLD_LOCAL`, in `src/prim_linalg.cpp`;
plain loops are used if that fails) and calls `__sincos_stret` (in the bundled FFTW's `kernel/trig.c`). Both are system
symbols, not R API. `src/iaif_hpf_tables.h` and `src/iir_tables.h` hold filter taps and coefficients recorded from MATLAB
R2025b output (see `inst/COPYRIGHTS`); no MATLAB code is included.

## Size
The source tarball is 4,719,996 bytes (4.7 MB, under the 5 MB guidance); the vendored FFTW and fdlibm and the fixture
subset are part of it. The installed `libs` directory is about 2.4 MB. The tests run on a fixture subset (tools/cran_fixtures.txt);
tests that need the full corpus are skipped. `R CMD check` reported no installed-size note.

## Platform notes
* On macOS arm64 the numerical results are bit-identical to MATLAB R2025b for most of the package (see `NEWS.md`,
  `QUIRKS.md`). On Linux and Windows the FFT twiddles come from the bundled fdlibm; with the Apple branch switched off about a quarter
  of the FFT values differ from MATLAB in the last bits (not run on those platforms), so results are close but not identical. The tests use the tight bounds only on macOS arm64 outside CRAN (`NOT_CRAN` not `"true"` selects
  the earlier bounds on CRAN's machines) and keep the earlier bounds elsewhere.
* The OpenMP option `covarepr.threads` defaults to 2 threads, as in 0.2.x.
