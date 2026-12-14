# Wrapped normal distribution

Density and distribution function of the normal distribution wrapped
around the circle, summing `2N + 1` periods. The distribution function
is not normalised at the left edge: it equals the cdf of a wrapped
normal evaluated at `x` with the integer offset `N` removed, as in
COVAREP.

## Usage

``` r
cvp_wrappednormpdf(x, m, s, N = 10)

cvp_wrappednormcdf(x, m, s, N = 10)
```

## Arguments

- x:

  Angles in radians (vector or matrix).

- m, s:

  Mean and standard deviation (single numbers).

- N:

  Number of periods on each side.

## Value

Same shape as `x`.
