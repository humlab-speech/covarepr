# covarepr (development)

* New exports `cvp_hspec2spec()`, `cvp_hspec2fwcep()` and `cvp_fwcep2hspec()` (COVAREP's half-spectrum helpers, mel warping), tested against MATLAB R2025b. The exported helpers reject non-finite input; `cvp_mcep_te()` still propagates NaN per frame.
* Numerics follow MATLAB R2025b bit for bit on macOS arm64: FFTs use a vendored FFTW 3.3.8 (replacing pocketfft),
  elementary functions a vendored fdlibm 5.3, and `sum`/`mean`/`std`/`var` inside the algorithms (and `sum(win)` in
  `cvp_sin_analysis()`'s `normstr`) MATLAB's summation order. From 89000 elements MATLAB's sum depends on its thread
  count; the port uses the one-thread order. `dot`, `norm` and matrix products (Accelerate BLAS) are not reproduced.
* `cvp_hann()` now evaluates the window in MATLAB's `gencoswin` order and is bit-identical to MATLAB R2025b.
* The FFT backend is the vendored FFTW 3.3.8 (no pocketfft); on macOS arm64 FFTs and elementary functions are
  bit-identical to MATLAB, and the OpenMP option `covarepr.threads` is validated as a positive whole number.
* Tests now include wrapper release-gate fixtures, CRAN-subset and fixture-integrity checks, direct EGG-helper and
  `mcep_te` fixtures, thread-invariance checks, and the FFT plan-cache/concurrency stress tests.

# covarepr 0.2.1

* Filter designs at 50 kHz, the rate of the Saarbruecken Voice Database, are tabulated: `cvp_polarity_reskew()`,
  `cvp_gci_sedreams()` and the other functions with COVAREP's elliptic and Butterworth filters use MATLAB's own
  coefficients and `filtfilt` initial states there, as at 8 to 96 kHz, and no longer warn at 50 kHz.

# covarepr 0.2.0

* `cvp_peakslope()` and `cvp_mdq()`: faster wavelet filtering (zero taps skipped, outputs blocked in registers,
  OpenMP across outputs; option `covarepr.threads`, default 2). Output is bit-identical to 0.1.0 for any thread count.
* `cvp_env_te()` (and so `cvp_mcep_te()`): the iteration runs in C++ with real FFTs, as MATLAB's `ifft(..., 'symmetric')`
  and `fft`, and OpenMP across spectra. Relative error against the MATLAB fixtures drops from 2.4e-14 to 3.1e-15;
  iteration counts unchanged. `mcep_te` on a1 about 3 times faster.
* `cvp_spec_getsins_f0()` (and so `cvp_sin_analysis()`): the nearest spectral peak of each harmonic is found by
  binary search instead of a peaks-by-harmonics distance matrix; same result as `which.min`, bit-identical output,
  `sin_analysis` on a1 about 2.4 times faster.
* `cvp_mcep_te()` and the HMPD cepstral compression call `hspec2fwcep` once for all frames (mel grid and FFT
  plan shared, OpenMP across frames) instead of once per frame from R; bit-identical output.

# covarepr 0.1.0

* First release: C++ port of the COVAREP voice analysis algorithms, verified against MATLAB output.
* Pipeline: `cvp_polarity_reskew()`, `cvp_pitch_srh()`, `cvp_gci_sedreams()`, `cvp_iaif_gci()`.
* `cvp_mcep_te()`: COVAREP's mel cepstrum of the true envelope (the `COVAREP_feature_extraction` chain), also returning the envelopes.
* Voice quality, voice activity, creaky voice, EGG, formant, envelope, sinusoidal and HMPD vocoder functions.
* Vignettes `covarepr` and `voice-quality`; bundled 2.5 s speech sample in `inst/extdata`.
* References are in `inst/REFERENCES.bib` and cited with Rdpack.
