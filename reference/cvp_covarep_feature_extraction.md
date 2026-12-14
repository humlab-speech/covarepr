# COVAREP feature extraction for a signal

The features of COVAREP's `COVAREP_feature_extraction` at a regular time
step: F0 and voicing (SRH), the voice quality parameters NAQ, QOQ, H1H2,
PSP (IAIF with SEDREAMS closure instants), MDQ, peak slope, Rd and its
confidence (`cvp_rd_msp`), the creak probability, 25 mel cepstral
coefficients of the true envelope and the HMPD phase features (25
log-scale phase means, 13 phase deviations). The script reads every wav
file of a directory and saves a .mat file; this takes a signal. Random
phases in the HMPD features use R's generator.

## Usage

``` r
cvp_covarep_feature_extraction(x, fs, sample_rate = 0.01)
```

## Arguments

- x:

  Mono signal (vector, at least about 0.5 s of speech).

- fs:

  Sampling rate in Hz.

- sample_rate:

  Time step in seconds (default 0.01).

## Value

A list with `features` (matrix with named columns, NaN replaced by 0)
and `time`, the 1-based sample numbers of its rows.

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
[`cvp_covarep_feature_formant_extraction_perfile()`](https://humlab-speech.github.io/covarepr/reference/cvp_covarep_feature_formant_extraction_perfile.md),
[`cvp_covarep_formant_extraction()`](https://humlab-speech.github.io/covarepr/reference/cvp_covarep_formant_extraction.md)
