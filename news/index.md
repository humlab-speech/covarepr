# Changelog

## covarepr 0.3.0

### Numerics now follow MATLAB R2025b bit for bit (on Apple arm64)

- FFTs use a vendored FFTW 3.3.8, the library MATLAB ships (scalar
  codelets, no fused multiply-add, `FFTW_ESTIMATE`, real transforms for
  real data). It replaces pocketfft. Elementary functions (`cos`, `exp`,
  `log`, `pow`, `hypot`, `asin`, `atan2`, `erfc` and the rest, plus
  complex `abs`, `angle`, `exp`, `sqrt`) use a vendored fdlibm 5.3,
  MATLAB’s libm.
- The order of operations of MATLAB’s `sum`/`mean`/`std`/`var`, `filter`
  (fused multiply-add in long filters, 512-output FIR chunks), `firls`
  (Gram matrix solved by Cholesky), `kaiser` (`besseli`) and `resample`
  (`upfirdn`) is reproduced. From 89000 elements MATLAB’s `sum` depends
  on its thread count; the port uses the one-thread order, so sums of
  more than 89000 elements (about 2 s of audio at 44.1 kHz) can differ
  in the last bits from a default multithreaded MATLAB session. `dot`,
  `norm` and matrix products (Apple Accelerate) are not reproduced.
- On macOS arm64, all 178 rows of the wrapper release gate and core
  table (28 failed before) are within the default tolerance (1e-10
  relative + 1e-12 absolute) and 141 are exactly equal to MATLAB. The
  VAD posteriors that were off by up to 2.9e-9 are within 4.9e-14, and
  H1H2 of `a1_win_44k_16` is exact because the IAIF high-pass taps at
  the tabulated sampling rates are now recorded from MATLAB
  (`firls(828)` itself still differs through Accelerate).
- Bit-identity holds on macOS arm64 only. MATLAB’s FFTW twiddles equal
  Apple’s `__sincos_stret`; Linux and Windows compute twiddles with the
  vendored fdlibm `sin`/`cos` (the same on both), and on the macOS arm64
  fixtures about a quarter of the FFT output values then differ from
  MATLAB in the last bits (the same check without the Apple branch; not
  run on Linux or Windows). There FFT results are close, not identical,
  and the earlier parity bounds apply. Linux on arm64, Intel macOS and
  macOS versions other than 27.3 are untested.
- Parity bounds on macOS arm64 are tightened to twice the measured error
  where that is below the earlier bound. They apply when the platform is
  macOS arm64 and the tests run outside CRAN, or when `CVP_EXACT=1` is
  set; `CVP_EXACT=0` forces the earlier bounds.
- `cvp_hann()` evaluates the window in MATLAB’s `gencoswin` order (94 of
  401 values at one length differed by 1 ulp) and `blackman` now uses
  the same order with `w(0) = 0`; both are bit-identical to MATLAB.
- `covarepr.threads` is validated as a positive whole number. FFT plans
  are cached (16 entries, mutex-guarded) with tests for concurrency and
  thread invariance.
- The source tarball grows to about 4.7 MB because of the vendored FFTW
  and fdlibm; the installed package is about 0.9 MB larger.

### New exports

- [`cvp_hspec2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2spec.md),
  [`cvp_hspec2fwcep()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2fwcep.md)
  and
  [`cvp_fwcep2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_fwcep2hspec.md):
  COVAREP’s half-spectrum helpers (mel warping), tested against MATLAB
  R2025b. They reject non-finite input;
  [`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md)
  still propagates NaN per frame.

### Remaining differences

Sites that are not exact (Accelerate `dot`/`norm`/matrix products;
`firls` for 16 or fewer or 192 or more unknowns; `imag(asin(1i*y))` in
computed elliptic designs, 2.5 % of values; complex `sqrt` in the
subnormal range; the matrix-product `dct`/`idct`; `sum` from 89000
elements) are listed in `QUIRKS.md`, sections “Numerics backend and
bit-exactness” and “Numerics: what is bit-identical to MATLAB”.

### Tests

- New: wrapper release-gate fixtures, CRAN-subset and fixture-integrity
  checks, direct EGG-helper and `mcep_te` fixtures, thread-invariance
  checks, FFT plan-cache and concurrency stress tests, and
  `test-numerics-*` identity tests against MATLAB.

## covarepr 0.2.1

- Filter designs at 50 kHz, the rate of the Saarbruecken Voice Database,
  are tabulated:
  [`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md),
  [`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md)
  and the other functions with COVAREP’s elliptic and Butterworth
  filters use MATLAB’s own coefficients and `filtfilt` initial states
  there, as at 8 to 96 kHz, and no longer warn at 50 kHz.

## covarepr 0.2.0

- [`cvp_peakslope()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakslope.md)
  and
  [`cvp_mdq()`](https://humlab-speech.github.io/covarepr/reference/cvp_mdq.md):
  faster wavelet filtering (zero taps skipped, outputs blocked in
  registers, OpenMP across outputs; option `covarepr.threads`, default
  2). Output is bit-identical to 0.1.0 for any thread count.
- [`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md)
  (and so
  [`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md)):
  the iteration runs in C++ with real FFTs, as MATLAB’s
  `ifft(..., 'symmetric')` and `fft`, and OpenMP across spectra.
  Relative error against the MATLAB fixtures drops from 2.4e-14 to
  3.1e-15; iteration counts unchanged. `mcep_te` on a1 about 3 times
  faster.
- [`cvp_spec_getsins_f0()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins_f0.md)
  (and so
  [`cvp_sin_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_analysis.md)):
  the nearest spectral peak of each harmonic is found by binary search
  instead of a peaks-by-harmonics distance matrix; same result as
  `which.min`, bit-identical output, `sin_analysis` on a1 about 2.4
  times faster.
- [`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md)
  and the HMPD cepstral compression call `hspec2fwcep` once for all
  frames (mel grid and FFT plan shared, OpenMP across frames) instead of
  once per frame from R; bit-identical output.

## covarepr 0.1.0

- First release: C++ port of the COVAREP voice analysis algorithms,
  verified against MATLAB output.
- Pipeline:
  [`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md),
  [`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md),
  [`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md),
  [`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md).
- [`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md):
  COVAREP’s mel cepstrum of the true envelope (the
  `COVAREP_feature_extraction` chain), also returning the envelopes.
- Voice quality, voice activity, creaky voice, EGG, formant, envelope,
  sinusoidal and HMPD vocoder functions.
- Vignettes `covarepr` and `voice-quality`; bundled 2.5 s speech sample
  in `inst/extdata`.
- References are in `inst/REFERENCES.bib` and cited with Rdpack.
