# Interpolate a table of time-stamped values

Linear interpolation between the rows of `values` (first column time,
other columns values), held constant outside the table. `fn` and `ifn`
transform the values before and after interpolating (e.g. `log` and
`exp`). The previous/next index and factor outputs of the MATLAB
function are not returned.

## Usage

``` r
cvp_interp1td(values, t, fn = NULL, ifn = NULL)
```

## Arguments

- values:

  Matrix, time in the first column, increasing.

- t:

  Times.

- fn, ifn:

  Optional transform and its inverse.

## Value

A vector of the interpolated values for one `t`; for several `t` a
matrix with `t` in the first column.

## See also

Other interpolation helpers:
[`cvp_gen_analysis_times()`](https://humlab-speech.github.io/covarepr/reference/cvp_gen_analysis_times.md),
[`cvp_harmscale2hertzscale()`](https://humlab-speech.github.io/covarepr/reference/cvp_harmscale2hertzscale.md),
[`cvp_interp1_fixnan()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1_fixnan.md),
[`cvp_interp1ordered()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1ordered.md),
[`cvp_irregsampling2uniformsampling()`](https://humlab-speech.github.io/covarepr/reference/cvp_irregsampling2uniformsampling.md)
