# Fill NaN by interpolating the valid samples

Fill NaN by interpolating the valid samples

## Usage

``` r
cvp_interp1_fixnan(x, method = "nearest")
```

## Arguments

- x:

  Numeric vector.

- method:

  `"nearest"` (default), `"linear"` or `"spline"`; values outside the
  valid range are extrapolated.

## Value

`x` with the NaN replaced; unchanged when it holds none.

## See also

Other interpolation helpers:
[`cvp_gen_analysis_times()`](https://humlab-speech.github.io/covarepr/reference/cvp_gen_analysis_times.md),
[`cvp_harmscale2hertzscale()`](https://humlab-speech.github.io/covarepr/reference/cvp_harmscale2hertzscale.md),
[`cvp_interp1ordered()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1ordered.md),
[`cvp_interp1td()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1td.md),
[`cvp_irregsampling2uniformsampling()`](https://humlab-speech.github.io/covarepr/reference/cvp_irregsampling2uniformsampling.md)
