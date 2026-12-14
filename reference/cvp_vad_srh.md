# Voice activity features: summed residual harmonics

Frame-wise (10 ms, 100 ms windows) strength of the harmonic peaks of a
linear prediction residual, using the summation of residual harmonics
criterion. The residual is resampled to 16 kHz when `fs` is higher.

## Usage

``` r
cvp_vad_srh(res, fs, F0min, F0max)
```

## Arguments

- res:

  Linear prediction residual, e.g. from
  [`cvp_lpcresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_lpcresidual.md).

- fs:

  Sampling rate in Hz.

- F0min, F0max:

  F0 search range in Hz.

## Value

A list: `SRHVal1`, the harmonic strength of the length-normalised
spectrum, and `SRHVal2`, of the unnormalised one. Each has one value per
frame with five zeros at both ends.

## Details

Based on Drugman and Alwan (2011) .

## References

Drugman T, Alwan A (2011). “Joint robust voicing detection and pitch
estimation based on residual harmonics.” In *Proceedings of
Interspeech*, 1973–1976.

## See also

Other voice activity detection:
[`cvp_vad_drugman()`](https://humlab-speech.github.io/covarepr/reference/cvp_vad_drugman.md),
[`cvp_vad_mfcc()`](https://humlab-speech.github.io/covarepr/reference/cvp_vad_mfcc.md)
