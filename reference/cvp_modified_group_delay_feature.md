# Modified group delay features

Modified group delay spectrogram and cepstral features of 25 ms frames,
after pre-emphasis, as used for detecting synthetic and converted
speech. Unlike the MATLAB original this takes a signal, not a file name.

## Usage

``` r
cvp_modified_group_delay_feature(
  speech,
  fs,
  rho = 0.4,
  gamma = 0.9,
  num_coeff = 12,
  frame_shift = 0.01
)
```

## Arguments

- speech:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

- rho, gamma:

  Shape parameters of the modified group delay spectrum.

- num_coeff:

  Number of cepstral coefficients (at most 256).

- frame_shift:

  Frame shift in seconds.

## Value

A list: `grp_phase`, the 257-bin modified group delay spectrogram with
one column per frame; `cep`, one row per frame and `num_coeff` columns;
and `ts`, the frame centres in seconds.

## Details

Based on Wu et al. (2012) .

## References

Wu Z, Chng ES, Li H (2012). “Detecting converted speech and natural
speech for anti-spoofing attack in speaker recognition.” In *Proceedings
of Interspeech*.

## See also

Other formant and cepstral analysis:
[`cvp_complex_cepstrum()`](https://humlab-speech.github.io/covarepr/reference/cvp_complex_cepstrum.md),
[`cvp_formant_cgdzp()`](https://humlab-speech.github.io/covarepr/reference/cvp_formant_cgdzp.md),
[`cvp_get_vowel_space()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vowel_space.md),
[`cvp_maximum_voiced_frequency()`](https://humlab-speech.github.io/covarepr/reference/cvp_maximum_voiced_frequency.md)
