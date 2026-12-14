# Maximum voiced frequency

Estimates, at each analysis instant, the frequency above which the
speech is noise-like, from the amplitude spectrum, the phase coherence
between harmonics and between glottal cycles. Five variants are
returned.

## Usage

``` r
cvp_maximum_voiced_frequency(wave, Fs, f0, t)
```

## Arguments

- wave:

  Speech signal, a numeric vector.

- Fs:

  Sampling rate in Hz, a whole number.

- f0:

  F0 in Hz at each analysis instant, `0` where unvoiced, e.g. F0 times
  voicing from
  [`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md).

- t:

  Analysis instants in seconds.

## Value

A list of five vectors in Hz, one value per instant: `AS_IHPC`,
`AS_IHPC_ICPC` (the two recommended), `AS`, `IHPC` and `ICPC`. An F0
below 11 Hz, or one so high that no harmonic fits below `Fs / 2`, is an
error, as in MATLAB.

## Details

Based on Drugman and Stylianou (2014) .

## References

Drugman T, Stylianou Y (2014). “Maximum voiced frequency estimation:
exploiting amplitude and phase spectra.” *IEEE Signal Processing
Letters*, **21**(10), 1230–1234.

## See also

Other formant and cepstral analysis:
[`cvp_complex_cepstrum()`](https://humlab-speech.github.io/covarepr/reference/cvp_complex_cepstrum.md),
[`cvp_formant_cgdzp()`](https://humlab-speech.github.io/covarepr/reference/cvp_formant_cgdzp.md),
[`cvp_get_vowel_space()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vowel_space.md),
[`cvp_modified_group_delay_feature()`](https://humlab-speech.github.io/covarepr/reference/cvp_modified_group_delay_feature.md)
