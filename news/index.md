# Changelog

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
