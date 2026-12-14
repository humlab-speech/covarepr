# Voice activity features: mel cepstra

Thirteen mel-warped cepstral coefficients of 30 ms frames every 10 ms,
after pre-emphasis, with each coefficient's mean removed.

## Usage

``` r
cvp_vad_mfcc(wave, fs)
```

## Arguments

- wave:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

## Value

A matrix with 13 rows and one column per frame.

## Details

Based on Drugman et al. (2015) .

## References

Drugman T, Stylianou Y, Kida Y, Akamine M (2015). “Voice activity
detection: merging source and filter-based information.” *IEEE Signal
Processing Letters*, **23**(2), 252–256.

## See also

Other voice activity detection:
[`cvp_vad_drugman()`](https://humlab-speech.github.io/covarepr/reference/cvp_vad_drugman.md),
[`cvp_vad_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_vad_srh.md)
