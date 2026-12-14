# COVAREP features and formants of a signal (per-file function)

The selected features of COVAREP's
`COVAREP_feature_formant_extraction_perfile` on a regular time grid
`(feature_fs/2*fs):(feature_fs*fs):length(x)`: f0, VUV, NAQ, QOQ, H1H2,
PSP, MDQ, HRF, peakSlope, Rd and Rd_conf, MCEP, HMPDM, HMPDD, the vowel
space, the formants F1-F5 and the VAD probability. The MATLAB function
reads an audio file and writes a .mat and/or .csv file; this takes a
signal and returns the table. Phase features use R's generator.
`options$F0max` cannot be given: in COVAREP the line setting its default
lacks an `end`, so with `F0max` the whole function body is skipped (and
MATLAB returns nothing); the port errors.

## Usage

``` r
cvp_covarep_feature_formant_extraction_perfile(x, fs, options = list())
```

## Arguments

- x:

  Signal (vector, or a matrix with `options$channel` selecting the
  column).

- fs:

  Sampling rate in Hz.

- options:

  List overriding `feature_fs = 0.01`, `gender = 0` (0, 1, 2),
  `features` (a subset of
  `f0, VUV, NAQ, QOQ, H1H2, PSP, MDQ, HRF, peakSlope, Rd, MCEP, HMPDM, HMPDD, vowelSpace, F, VAD`),
  `start = 0`, `stop = -1` (seconds), `mcep_order = 24`,
  `hmpdm_order = 24`, `hmpdd_order = 12`, `channel = 1`, `F0min = 50`,
  `hpfilt = 1`, `d = 0.99`, `LP_winLen = 0.025`, `LP_winShift = 0.005`,
  `fharmonic`, `use_ls`, `dftlen`. (`frames_keepspec` sets `dftlen`, as
  in COVAREP.) The `save_mat`/`save_csv` options are not used.

## Value

A data frame with `time` (seconds, plus `start`) and one column per
feature.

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
[`cvp_covarep_formant_extraction()`](https://humlab-speech.github.io/covarepr/reference/cvp_covarep_formant_extraction.md)
