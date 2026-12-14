# Formant tracks and vowel space of a signal

Corrects the polarity, tracks the formants with the chirp group delay
zero-phase method (`cvp_formant_cgdzp`, 30 ms frames) and computes the
vowel space of the first two formants (`cvp_get_vowel_space`). COVAREP's
`COVAREP_formant_extraction` does this for every wav file of a directory
and saves the result as a .mat file.

## Usage

``` r
cvp_covarep_formant_extraction(x, fs, sample_rate = 0.01)
```

## Arguments

- x:

  Signal (vector).

- fs:

  Sampling rate in Hz.

- sample_rate:

  Step of the output in seconds (default 0.01).

## Value

A list with `formants` (one row per output time, NaN replaced by 0, as
COVAREP saves them), `vowelSpace` and `time` (the sample indices,
1-based, of the output rows).

## Details

Based on Degottex et al. (2014) .

## References

Degottex G, Kane J, Drugman T, Raitio T, Scherer S (2014). “COVAREP – a
collaborative voice analysis repository for speech technologies.” In
*Proceedings of the IEEE International Conference on Acoustics, Speech
and Signal Processing (ICASSP)*, 960–964.
[doi:10.1109/ICASSP.2014.6853739](https://doi.org/10.1109/ICASSP.2014.6853739)
.

## See also

Other whole-signal feature extraction:
[`cvp_covarep_feature_extraction()`](https://humlab-speech.github.io/covarepr/reference/cvp_covarep_feature_extraction.md),
[`cvp_covarep_feature_formant_extraction_perfile()`](https://humlab-speech.github.io/covarepr/reference/cvp_covarep_feature_formant_extraction_perfile.md)
