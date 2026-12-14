# Linear interpolation of ordered data

Single sweep over increasing `x` and `xi` (COVAREP's `interp1ordered`).

## Usage

``` r
cvp_interp1ordered(x, y, xi, yid)
```

## Arguments

- x, y:

  Knots, `x` increasing.

- xi:

  Query points, increasing.

- yid:

  Value outside `[x[1], x[length(x)]]`.

## Value

Interpolated values, one per `xi`.

## See also

Other interpolation helpers:
[`cvp_gen_analysis_times()`](https://humlab-speech.github.io/covarepr/reference/cvp_gen_analysis_times.md),
[`cvp_harmscale2hertzscale()`](https://humlab-speech.github.io/covarepr/reference/cvp_harmscale2hertzscale.md),
[`cvp_interp1_fixnan()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1_fixnan.md),
[`cvp_interp1td()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1td.md),
[`cvp_irregsampling2uniformsampling()`](https://humlab-speech.github.io/covarepr/reference/cvp_irregsampling2uniformsampling.md)
