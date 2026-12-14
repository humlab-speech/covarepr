# Peak slope

Spectral slope of the maxima of an octave-band wavelet decomposition of
speech, per 10 ms frame (40 ms windows). Steeper (more negative) slopes
go with breathier, laxer phonation.

## Usage

``` r
cvp_peakslope(s, fs)
```

## Arguments

- s:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

## Value

A matrix with one row per frame and two columns: frame centre time (s)
and slope. Frames where the slope cannot be computed (silence) get 0.

## Details

Based on Kane and Gobl (2011); Kane and Gobl (2013) .

## References

Kane J, Gobl C (2011). “Identifying regions of non-modal phonation using
features of the voice source.” In *Proceedings of Interspeech*.  
  
Kane J, Gobl C (2013). “Wavelet maxima dispersion for breathy to tense
voice discrimination.” *IEEE Transactions on Audio, Speech, and Language
Processing*, **21**(6), 1170–1179.

## See also

Other voice quality:
[`cvp_cpp()`](https://humlab-speech.github.io/covarepr/reference/cvp_cpp.md),
[`cvp_detect_creaky_voice()`](https://humlab-speech.github.io/covarepr/reference/cvp_detect_creaky_voice.md),
[`cvp_get_vq_params()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vq_params.md),
[`cvp_mdq()`](https://humlab-speech.github.io/covarepr/reference/cvp_mdq.md),
[`cvp_se_vq()`](https://humlab-speech.github.io/covarepr/reference/cvp_se_vq.md)

## Examples

``` r
fs <- 16000
pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
ps <- cvp_peakslope(speech, fs)
```
