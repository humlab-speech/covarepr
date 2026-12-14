# Creaky voice detection

Detects creaky voice (vocal fry) with the neural network of Drugman,
Kane and Gobl, from 12 acoustic features (and their first and second
differences) every 10 ms: harmonic and residual-peak measures,
zero-crossing rate, energy, F0, and the power-peak, intra-frame
periodicity and inter-pulse similarity criteria of Ishi et al.

## Usage

``` r
cvp_detect_creaky_voice(x, fs)
```

## Arguments

- x:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

## Value

A list with two matrices of one row per 10 ms frame: `creak_pp`, the
network output (creak probability) and its sample number, and
`creak_bin`, the decision (probability above 0.3 after 3-point median
filtering) and its sample number.

## Details

Based on Drugman et al. (2014) .

## Differences from MATLAB

The Ishi band-pass is unstable above 22.05 kHz in MATLAB itself and
gives unreliable features there. MATLAB's `filtfilt` changes algorithm
at 10000 samples, so results for longer signals follow COVAREP only
approximately (see `QUIRKS.md`).

## References

Drugman T, Kane J, Gobl C (2014). “Data-driven detection and analysis of
the patterns of creaky voice.” *Computer Speech and Language*,
**28**(5), 1233–1253.

## See also

Other voice quality:
[`cvp_cpp()`](https://humlab-speech.github.io/covarepr/reference/cvp_cpp.md),
[`cvp_get_vq_params()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vq_params.md),
[`cvp_mdq()`](https://humlab-speech.github.io/covarepr/reference/cvp_mdq.md),
[`cvp_peakslope()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakslope.md),
[`cvp_se_vq()`](https://humlab-speech.github.io/covarepr/reference/cvp_se_vq.md)
