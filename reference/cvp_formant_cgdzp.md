# Formant tracking by chirp group delay

Tracks the first five formants by picking peaks in the differential
phase spectrum of the chirp z-transform of the zero-phase version of
each frame, then removes discontinuous tracks and fills gaps from
neighbouring frames.

## Usage

``` r
cvp_formant_cgdzp(wave, fs, frameSize = 30, frameShift = 10)
```

## Arguments

- wave:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

- frameSize, frameShift:

  Frame length and shift in ms.

## Value

A list: `formantPeaks`, a matrix with one row per frame and five columns
of frequencies in Hz (`0`: no estimate), and `t_analysis`, the frame
centres in seconds. Both are empty when the signal is shorter than one
frame.

## Details

Based on Bozkurt et al. (2004) .

## References

Bozkurt B, Doval B, D'Alessandro C, Dutoit T (2004). “Improved
differential phase spectrum processing for formant tracking.” In
*Proceedings of the International Conference on Spoken Language
Processing (ICSLP)*.

## See also

Other formant and cepstral analysis:
[`cvp_complex_cepstrum()`](https://humlab-speech.github.io/covarepr/reference/cvp_complex_cepstrum.md),
[`cvp_get_vowel_space()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vowel_space.md),
[`cvp_maximum_voiced_frequency()`](https://humlab-speech.github.io/covarepr/reference/cvp_maximum_voiced_frequency.md),
[`cvp_modified_group_delay_feature()`](https://humlab-speech.github.io/covarepr/reference/cvp_modified_group_delay_feature.md)
