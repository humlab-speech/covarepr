# Glottal closure instants

Locates the instants of glottal closure with the SEDREAMS method (Speech
Event Detection based on the Residual Excitation And Mean-based Signal).
Instants are reported in unvoiced stretches too; use the voicing
decision of
[`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md)
to discard them.

## Usage

``` r
cvp_gci_sedreams(wave, fs, f0mean, polarity, use_maxlpresidual = FALSE)
```

## Arguments

- wave:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

- f0mean:

  Typical F0 of the speaker in Hz, for example the median F0 of the
  voiced frames.

- polarity:

  `1` or `-1`, see
  [`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md).

- use_maxlpresidual:

  Use
  [`cvp_maxlpresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_maxlpresidual.md)
  instead of the conventional residual.

## Value

A list with

- gci:

  closure instants in seconds. The vector can end in unused entries with
  the value `-1 / fs`; keep the positive ones.

- MeanBasedSignal:

  the smoothed signal that delimits where each closure is searched for.

- res:

  the residual excitation signal.

## Details

Based on Drugman et al. (2012) .

## References

Drugman T, Thomas M, Gudnason J, Naylor P, Dutoit T (2012). “Detection
of glottal closure instants from speech signals: a quantitative review.”
*IEEE Transactions on Audio, Speech, and Language Processing*,
**20**(3), 994–1006.

## See also

Other pitch, polarity and closure instants:
[`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md),
[`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md)

## Examples

``` r
fs <- 16000
pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
gci <- cvp_gci_sedreams(speech, fs, f0mean = 120, polarity = 1)$gci
gci <- gci[gci > 0]
head(diff(gci))
#> [1] 0.0095000 0.0083125 0.0083125 0.0083125 0.0083125 0.0083125
```
