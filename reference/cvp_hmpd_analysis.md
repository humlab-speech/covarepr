# HMPD vocoder analysis

Harmonic analysis (`cvp_sin_analysis`, adaptive least squares at four
instants per period) followed by the features of the Harmonic Model +
Phase Distortion vocoder: the amplitude envelope, the phase mean (PDM)
and the phase deviation (PDD), resampled on a regular time grid. Without
`f0s` the f0 is estimated with `cvp_pitch_srh`. Phase features use R's
generator (random phases for missing harmonics). The `highpass` option
(needs `ellip`) is not ported.

## Usage

``` r
cvp_hmpd_analysis(wav, fs, f0s = NULL, opt = list())
```

## Arguments

- wav:

  Signal (vector).

- fs:

  Sampling rate in Hz.

- f0s:

  Matrix of times and f0 (zeros for unvoiced), or `NULL` to estimate it.

- opt:

  List overriding
  [`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md).

## Value

A list: `f0s` (regular times and f0), `AE`, `PDM`, `PDD` (one row per
time), `opt`, and the sinusoidal `frames`.

## Details

Based on Degottex and Erro (2014) .

## References

Degottex G, Erro D (2014). “A uniform phase representation for the
harmonic model in speech synthesis applications.” *EURASIP Journal on
Audio, Speech, and Music Processing*, **2014**(38).

## See also

Other HMPD vocoder:
[`cvp_fillf0()`](https://humlab-speech.github.io/covarepr/reference/cvp_fillf0.md),
[`cvp_hlin2hlog()`](https://humlab-speech.github.io/covarepr/reference/cvp_hlin2hlog.md),
[`cvp_hmpd_amplitude_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_decompress.md),
[`cvp_hmpd_amplitude_envelope_estimate()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_envelope_estimate.md),
[`cvp_hmpd_features_compress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_features_compress.md),
[`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md),
[`cvp_hmpd_phase_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_decompress.md),
[`cvp_hmpd_phase_pdd_correction()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_pdd_correction.md),
[`cvp_hmpd_synthesis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_synthesis.md),
[`cvp_philin2philog()`](https://humlab-speech.github.io/covarepr/reference/cvp_philin2philog.md)
