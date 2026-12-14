# Cepstral peak prominence

Prominence of the cepstral peak in the F0 range 50-500 Hz, a measure of
voicing strength and breathiness, in 40 ms frames.

## Usage

``` r
cvp_cpp(x, fs, smoothOpt = FALSE, normOpt = c("mean", "line", "nonorm"))
```

## Arguments

- x:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

- smoothOpt:

  Smooth the cepstrogram over time and quefrency (10 point moving
  averages) and use a 2 ms frame shift instead of 10 ms.

- normOpt:

  Reference level subtracted from the peak: `"mean"` (default), `"line"`
  (regression line, as Hillenbrand et al.) or `"nonorm"`.

## Value

A matrix with one row per frame and two columns: the prominence and the
sample number (1-based) of the frame centre. Note that COVAREP's own
`cpp.m` first multiplies the signal by 0.03 (`[1 - 0.97]`, evidently
meant as a pre-emphasis filter); this is reproduced.

## Details

Based on Hillenbrand et al. (1994) .

## References

Hillenbrand J, Cleveland RA, Erickson RL (1994). “Acoustic correlates of
breathy vocal quality.” *Journal of Speech and Hearing Research*,
**37**(4), 769–778.
[doi:10.1044/jshr.3704.769](https://doi.org/10.1044/jshr.3704.769) .

## See also

Other voice quality:
[`cvp_detect_creaky_voice()`](https://humlab-speech.github.io/covarepr/reference/cvp_detect_creaky_voice.md),
[`cvp_get_vq_params()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vq_params.md),
[`cvp_mdq()`](https://humlab-speech.github.io/covarepr/reference/cvp_mdq.md),
[`cvp_peakslope()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakslope.md),
[`cvp_se_vq()`](https://humlab-speech.github.io/covarepr/reference/cvp_se_vq.md)
