# Glottal closure instants by SE-VQ

Locates glottal closure instants by dynamic programming over peaks of
the linear prediction residual inside intervals set by a mean-based
signal. Designed for a roughly constant F0; creaky voice can be handled
with a post-processing step. (COVAREP's variable-F0 version
`se_vq_varf0` calls a function that is not part of COVAREP and cannot
run, so it is not included.)

## Usage

``` r
cvp_se_vq(x, fs, F0mean, creak = NULL)
```

## Arguments

- x:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

- F0mean:

  Mean F0 of the voiced speech in Hz, for example from
  [`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md).

- creak:

  Optional: a vector as long as `x` that is 1 where creaky voice was
  detected, to clean up closure instants in those regions.

## Value

Closure instants in seconds. Warns when no MATLAB-tabulated filter
exists for `fs` (see
[covarepr](https://humlab-speech.github.io/covarepr/reference/covarepr-package.md)).

## Details

Based on Kane and Gobl (2013) .

## References

Kane J, Gobl C (2013). “Evaluation of glottal closure instant detection
in a range of voice qualities.” *Speech Communication*, **55**(2),
295–314.

## See also

[`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md)

Other voice quality:
[`cvp_cpp()`](https://humlab-speech.github.io/covarepr/reference/cvp_cpp.md),
[`cvp_detect_creaky_voice()`](https://humlab-speech.github.io/covarepr/reference/cvp_detect_creaky_voice.md),
[`cvp_get_vq_params()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vq_params.md),
[`cvp_mdq()`](https://humlab-speech.github.io/covarepr/reference/cvp_mdq.md),
[`cvp_peakslope()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakslope.md)
