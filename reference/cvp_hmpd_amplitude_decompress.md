# Decompress the HMPD amplitude to harmonic log amplitudes and phases

Decompress the HMPD amplitude to harmonic log amplitudes and phases

## Usage

``` r
cvp_hmpd_amplitude_decompress(AE, f0s, fs, opt)
```

## Arguments

- AE:

  Encoded amplitude, one frame per row.

- f0s:

  Matrix of times and (filled) f0.

- fs:

  Sampling rate in Hz.

- opt:

  List with `defdbamp` and `enc` (a list with `dftlen`, `amp_enc_method`
  0 harmonic amplitudes, 1 envelope; `amp_f0norm`). Method 2 (cepstral)
  fails in COVAREP and is an error here.

## Value

A list with the log amplitudes `AH` and the minimum-phase phases `APH`
(columns: DC and harmonics).

## See also

Other HMPD vocoder:
[`cvp_fillf0()`](https://humlab-speech.github.io/covarepr/reference/cvp_fillf0.md),
[`cvp_hlin2hlog()`](https://humlab-speech.github.io/covarepr/reference/cvp_hlin2hlog.md),
[`cvp_hmpd_amplitude_envelope_estimate()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_envelope_estimate.md),
[`cvp_hmpd_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_analysis.md),
[`cvp_hmpd_features_compress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_features_compress.md),
[`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md),
[`cvp_hmpd_phase_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_decompress.md),
[`cvp_hmpd_phase_pdd_correction()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_pdd_correction.md),
[`cvp_hmpd_synthesis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_synthesis.md),
[`cvp_philin2philog()`](https://humlab-speech.github.io/covarepr/reference/cvp_philin2philog.md)
