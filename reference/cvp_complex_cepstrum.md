# Glottal source by complex cepstrum decomposition

Estimates the glottal flow derivative by isolating the maximum-phase
(anti-causal) component of each voiced glottal cycle, in a window
centred on the closure instant.

## Usage

``` r
cvp_complex_cepstrum(wave, fs, gci, f0, vuv)
```

## Arguments

- wave:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

- gci:

  Glottal closure instants in seconds, e.g. from
  [`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md).

- f0, vuv:

  F0 in Hz and voicing decision (0/1) every 10 ms, e.g. from
  [`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md).

## Value

A numeric vector the length of `wave`. Warns when no tabulated low-pass
design exists for `fs`.

## Details

Based on Drugman et al. (2011) .

## References

Drugman T, Bozkurt B, Dutoit T (2011). “Causal-anticausal decomposition
of speech using complex cepstrum for glottal source estimation.” *Speech
Communication*, **53**(6), 855–866.

## See also

Other formant and cepstral analysis:
[`cvp_formant_cgdzp()`](https://humlab-speech.github.io/covarepr/reference/cvp_formant_cgdzp.md),
[`cvp_get_vowel_space()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vowel_space.md),
[`cvp_maximum_voiced_frequency()`](https://humlab-speech.github.io/covarepr/reference/cvp_maximum_voiced_frequency.md),
[`cvp_modified_group_delay_feature()`](https://humlab-speech.github.io/covarepr/reference/cvp_modified_group_delay_feature.md)
