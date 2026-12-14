# Linear prediction residual

Removes the vocal tract resonances from speech by linear prediction in
short overlapping windows, leaving an estimate of the excitation signal.

## Usage

``` r
cvp_lpcresidual(x, L, shift, order)
```

## Arguments

- x:

  Speech signal, a numeric vector.

- L:

  Window length in samples, for example `0.025 * fs` (25 ms).

- shift:

  Window shift in samples, for example `0.005 * fs` (5 ms).

- order:

  Order of the linear prediction, for example `fs / 1000 + 2`. `L`,
  `shift` and `order` are rounded to whole samples.

## Value

A list with

- res:

  the residual, as long as `x`, scaled so that its largest absolute
  value is 1.

- LPCcoeff:

  a matrix of predictor coefficients with `order + 1` rows and
  `round(length(x) / shift)` columns, one per window. Columns after the
  last complete window are zero.

## See also

[`cvp_maxlpresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_maxlpresidual.md)

Other linear prediction residuals:
[`cvp_maxlpresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_maxlpresidual.md)

## Examples

``` r
fs <- 16000
pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
r <- cvp_lpcresidual(speech, 0.025 * fs, 0.005 * fs, fs / 1000 + 2)
plot(r$res[1:800], type = "l")
```
