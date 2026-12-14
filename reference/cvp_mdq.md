# Maxima dispersion quotient

Dispersion of the wavelet maxima around the glottal closure instants of
a linear prediction residual, relative to the pitch period. Higher
values go with breathier phonation.

## Usage

``` r
cvp_mdq(res, fs, GCI)
```

## Arguments

- res:

  Linear prediction residual (see
  [`cvp_lpcresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_lpcresidual.md)).

- fs:

  Sampling rate in Hz.

- GCI:

  Glottal closure instants in seconds (see
  [`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md)).
  Duplicates are removed and the instants sorted; at least two distinct
  instants are needed.

## Value

A matrix with one row per distinct instant and two columns: time (s) and
the quotient. Instants too close to the ends of `res` get 0.

## Details

Based on Kane and Gobl (2013) .

## References

Kane J, Gobl C (2013). “Wavelet maxima dispersion for breathy to tense
voice discrimination.” *IEEE Transactions on Audio, Speech, and Language
Processing*, **21**(6), 1170–1179.

## See also

Other voice quality:
[`cvp_cpp()`](https://humlab-speech.github.io/covarepr/reference/cvp_cpp.md),
[`cvp_detect_creaky_voice()`](https://humlab-speech.github.io/covarepr/reference/cvp_detect_creaky_voice.md),
[`cvp_get_vq_params()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vq_params.md),
[`cvp_peakslope()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakslope.md),
[`cvp_se_vq()`](https://humlab-speech.github.io/covarepr/reference/cvp_se_vq.md)
