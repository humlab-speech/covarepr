# Phase on a linear harmonic scale to a logarithmic one

Averages (circular mean) the phases of the harmonics that fall in each
log-scale bin; empty bins get random phases (R's generator).

## Usage

``` r
cvp_philin2philog(philin, Hb, Hmax = NULL, order = NULL)
```

## Arguments

- philin:

  Phases per harmonic.

- Hb:

  Either the index map from `cvp_hlin2hlog` (then leave `Hmax` and
  `order` out), or `Hb` as there.

- Hmax, order:

  As in `cvp_hlin2hlog`.

## Value

Phases on the log scale, `order` values.

## See also

Other HMPD vocoder:
[`cvp_fillf0()`](https://humlab-speech.github.io/covarepr/reference/cvp_fillf0.md),
[`cvp_hlin2hlog()`](https://humlab-speech.github.io/covarepr/reference/cvp_hlin2hlog.md),
[`cvp_hmpd_amplitude_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_decompress.md),
[`cvp_hmpd_amplitude_envelope_estimate()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_envelope_estimate.md),
[`cvp_hmpd_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_analysis.md),
[`cvp_hmpd_features_compress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_features_compress.md),
[`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md),
[`cvp_hmpd_phase_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_decompress.md),
[`cvp_hmpd_phase_pdd_correction()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_pdd_correction.md),
[`cvp_hmpd_synthesis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_synthesis.md)
