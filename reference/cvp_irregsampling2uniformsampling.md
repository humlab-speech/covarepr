# Irregularly sampled tracks to a uniform time grid

Each column of `X` (sampled at times `T`) is interpolated onto `nT`;
times outside `T` get `def`. `fn` and `ifn` transform the data before
and after interpolating. The `usemex` option of the MATLAB function is
not needed.

## Usage

``` r
cvp_irregsampling2uniformsampling(
  T,
  X,
  nT,
  fn = NULL,
  ifn = NULL,
  method = "linear",
  def = NaN
)
```

## Arguments

- T:

  Sample times.

- X:

  Vector or matrix with one row per time in `T`.

- nT:

  New times.

- fn, ifn:

  Optional transform and its inverse (default identity).

- method:

  `"linear"`, `"nearest"` or `"spline"`.

- def:

  Value outside the range of `T`.

## Value

Matrix with `length(nT)` rows and `ncol(X)` columns.

## See also

Other interpolation helpers:
[`cvp_gen_analysis_times()`](https://humlab-speech.github.io/covarepr/reference/cvp_gen_analysis_times.md),
[`cvp_harmscale2hertzscale()`](https://humlab-speech.github.io/covarepr/reference/cvp_harmscale2hertzscale.md),
[`cvp_interp1_fixnan()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1_fixnan.md),
[`cvp_interp1ordered()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1ordered.md),
[`cvp_interp1td()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1td.md)
