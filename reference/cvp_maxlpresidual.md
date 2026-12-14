# Maximum-phase linear prediction residual

A residual that allows for the maximum-phase part of the glottal source.
It is usually sparser, with clearer excitation peaks, than the
conventional residual of
[`cvp_lpcresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_lpcresidual.md).
Windows are 25 ms long and 10 ms apart.

## Usage

``` r
cvp_maxlpresidual(s, fs, order)
```

## Arguments

- s:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz.

- order:

  Total prediction order, for example `fs / 1000 + 2`.

## Value

The residual, a numeric vector as long as `s`, scaled so that its
largest absolute value is 1.

## Details

Based on Drugman (2014) .

## References

Drugman T (2014). “Maximum phase modeling for sparse linear prediction
of speech.” *IEEE Signal Processing Letters*, **21**(2), 185–189.

## See also

Other linear prediction residuals:
[`cvp_lpcresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_lpcresidual.md)

## Examples

``` r
fs <- 16000
pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
res <- cvp_maxlpresidual(speech, fs, fs / 1000 + 2)
plot(res[1:800], type = "l")
```
