# Analysis instants

Analysis instants

## Usage

``` r
cvp_gen_analysis_times(
  wav,
  fs,
  tmargin,
  usesampletimes = TRUE,
  method = 3,
  ...
)
```

## Arguments

- wav:

  Signal (only its length is used).

- fs:

  Sampling rate in Hz.

- tmargin:

  Margin in seconds kept free at both ends.

- usesampletimes:

  Round the instants to sample times.

- method:

  `0` regular grid, `1` the f0 times, optionally subdivided, `2`
  instants adapted to the f0 curve. (COVAREP's default, 3, fails there
  as well.)

- ...:

  `method` 0: the step in seconds. Methods 1 and 2: the f0 matrix (time,
  f0) and the number of instants per f0 value (method 1) or per period
  (method 2).

## Value

Column vector of times in seconds.

## See also

Other interpolation helpers:
[`cvp_harmscale2hertzscale()`](https://humlab-speech.github.io/covarepr/reference/cvp_harmscale2hertzscale.md),
[`cvp_interp1_fixnan()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1_fixnan.md),
[`cvp_interp1ordered()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1ordered.md),
[`cvp_interp1td()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1td.md),
[`cvp_irregsampling2uniformsampling()`](https://humlab-speech.github.io/covarepr/reference/cvp_irregsampling2uniformsampling.md)
