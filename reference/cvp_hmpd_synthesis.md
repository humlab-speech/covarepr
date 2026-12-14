# HMPD vocoder synthesis

Decodes the amplitude and phase features and sums the harmonics along
the interpolated f0 and phase tracks. Random phases (beyond the
features, and with `rps_randunvoiced`) use R's generator.

## Usage

``` r
cvp_hmpd_synthesis(f0s, AE, PDM, PDD, fs, wavlen = NULL, opt = list())
```

## Arguments

- f0s:

  Matrix of times and f0 (0 marks unvoiced frames).

- AE, PDM, PDD:

  Features from `cvp_hmpd_analysis` (`PDM`/`PDD` may be `NULL`).

- fs:

  Sampling rate in Hz.

- wavlen:

  Length of the output in samples (default `round(fs * last time)`).

- opt:

  List with `enc` (the analysis options), `amp_minphasegain = 1`,
  `pd_gain = 1`, `rps_randunvoiced = FALSE`, `pdv_corrthresh = 0.75`,
  `defdbamp = -300`.

## Value

A list with `syn` and `opt`.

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
[`cvp_hmpd_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_analysis.md),
[`cvp_hmpd_features_compress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_features_compress.md),
[`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md),
[`cvp_hmpd_phase_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_decompress.md),
[`cvp_hmpd_phase_pdd_correction()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_pdd_correction.md),
[`cvp_philin2philog()`](https://humlab-speech.github.io/covarepr/reference/cvp_philin2philog.md)
