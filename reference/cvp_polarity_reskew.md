# Speech polarity

Detects whether a recording is inverted, which some microphones and
recording chains cause. Closure instant detection and inverse filtering
assume the right polarity, so multiply the signal by the result before
using them. Uses the RESKEW method (residual excitation skewness).

## Usage

``` r
cvp_polarity_reskew(s, fs, use_maxlpresidual = FALSE)
```

## Arguments

- s:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

- use_maxlpresidual:

  Use
  [`cvp_maxlpresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_maxlpresidual.md)
  instead of the conventional residual.

## Value

`1` (correct) or `-1` (inverted). Signals without usable content can
give `0` or `NaN`.

## Details

Based on Drugman (2013) .

## References

Drugman T (2013). “Residual excitation skewness for automatic speech
polarity detection.” *IEEE Signal Processing Letters*, **20**(4),
387–390.

## See also

Other pitch, polarity and closure instants:
[`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md),
[`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md)

## Examples

``` r
fs <- 16000
pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
polarity <- cvp_polarity_reskew(speech, fs)
speech <- polarity * speech
```
