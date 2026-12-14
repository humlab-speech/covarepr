# Pitch and voicing

Estimates the fundamental frequency (F0) and a voicing decision in 100
ms frames with the Summation of Residual Harmonics (SRH) method, which
holds up well in noise. Signals sampled above 16 kHz are resampled to 16
kHz first.

## Usage

``` r
cvp_pitch_srh(wave, fs, f0min, f0max, hopsize = 10)
```

## Arguments

- wave:

  Speech signal, a numeric vector of at least 100 ms.

- fs:

  Sampling rate in Hz, a whole number of at least 1000.

- f0min, f0max:

  Lowest and highest F0 to consider, in Hz. The range is narrowed
  automatically around the speaker's typical F0.

- hopsize:

  Time between frames in milliseconds.

## Value

A list of vectors with one element per frame:

- F0s:

  F0 in Hz, given for unvoiced frames too.

- VUVDecisions:

  1 for voiced frames, 0 for unvoiced.

- SRHVal:

  strength of the harmonic evidence behind the decision.

- time:

  frame centre in seconds.

## Details

Based on Drugman and Alwan (2011) .

## References

Drugman T, Alwan A (2011). “Joint robust voicing detection and pitch
estimation based on residual harmonics.” In *Proceedings of
Interspeech*, 1973–1976.

## See also

Other pitch, polarity and closure instants:
[`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md),
[`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md)

## Examples

``` r
fs <- 16000
pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
pitch <- cvp_pitch_srh(speech, fs, f0min = 50, f0max = 500)
median(pitch$F0s[pitch$VUVDecisions == 1])
#> [1] 361
```
