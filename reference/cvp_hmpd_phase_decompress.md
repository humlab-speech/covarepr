# Decompress the HMPD phase to relative phase shifts

Rebuilds the relative phase shift of the harmonics of each frame from
the phase mean `PDM` and phase deviation `PDD` (random wrapped normal
phase with the deviation as spread, then a cumulative sum); harmonics
beyond the features get random phase. Uses R's generator.

## Usage

``` r
cvp_hmpd_phase_decompress(PDM, PDD, f0s, fs, opt)
```

## Arguments

- PDM, PDD:

  Phase mean and deviation per frame (rows), or `NULL`.

- f0s:

  Matrix of times and f0.

- fs:

  Sampling rate in Hz.

- opt:

  List with `pdv_corrthresh` and `enc` (`dftlen`, `pdm_log`, `pdd_log`;
  `pdd_log = TRUE` fails in COVAREP and is an error here).

## Value

Matrix of phases, one row per frame, DC plus harmonics.

## See also

Other HMPD vocoder:
[`cvp_fillf0()`](https://humlab-speech.github.io/covarepr/reference/cvp_fillf0.md),
[`cvp_hlin2hlog()`](https://humlab-speech.github.io/covarepr/reference/cvp_hlin2hlog.md),
[`cvp_hmpd_amplitude_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_decompress.md),
[`cvp_hmpd_amplitude_envelope_estimate()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_envelope_estimate.md),
[`cvp_hmpd_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_analysis.md),
[`cvp_hmpd_features_compress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_features_compress.md),
[`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md),
[`cvp_hmpd_phase_pdd_correction()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_pdd_correction.md),
[`cvp_hmpd_synthesis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_synthesis.md),
[`cvp_philin2philog()`](https://humlab-speech.github.io/covarepr/reference/cvp_philin2philog.md)
