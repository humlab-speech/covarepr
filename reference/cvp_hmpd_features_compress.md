# Compress HMPD features

Cepstral (mel) coding of the amplitude envelope (`amp_enc_method = 2`
with `amp_log`), log-scale averaging of the phase mean (`pdm_log`) and
mel-cepstral coding of the phase deviation (`pdd_log`). The
linear-cepstrum amplitude coding needs `spec2rcc`, which COVAREP lacks
(MATLAB fails; the port errors).

## Usage

``` r
cvp_hmpd_features_compress(AE, PDM, PDD, fs, opt)
```

## Arguments

- AE, PDM, PDD:

  Feature matrices, one frame per row.

- fs:

  Sampling rate in Hz.

- opt:

  List with `amp_enc_method`, `amp_log`, `amp_order`, `pdm_log`,
  `pdm_log_hb`, `pdm_order`, `pdd_log`, `pdd_order`, `dftlen`.

## Value

A list with the compressed `AE`, `PDM`, `PDD`.

## See also

Other HMPD vocoder:
[`cvp_fillf0()`](https://humlab-speech.github.io/covarepr/reference/cvp_fillf0.md),
[`cvp_hlin2hlog()`](https://humlab-speech.github.io/covarepr/reference/cvp_hlin2hlog.md),
[`cvp_hmpd_amplitude_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_decompress.md),
[`cvp_hmpd_amplitude_envelope_estimate()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_envelope_estimate.md),
[`cvp_hmpd_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_analysis.md),
[`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md),
[`cvp_hmpd_phase_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_decompress.md),
[`cvp_hmpd_phase_pdd_correction()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_pdd_correction.md),
[`cvp_hmpd_synthesis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_synthesis.md),
[`cvp_philin2philog()`](https://humlab-speech.github.io/covarepr/reference/cvp_philin2philog.md)
