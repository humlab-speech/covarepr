# Harmonic amplitudes to a regular frequency axis

Row `n` of `X` holds amplitudes of the harmonics of `f0s[n, 2]`. Each
row with at least two valid values is interpolated onto the bins
`0 .. dftlen/2` of a `dftlen`-point spectrum; other rows stay NaN. With
`dcval`, a value is added at 0 Hz and at 0.95 f0.

## Usage

``` r
cvp_harmscale2hertzscale(
  X,
  f0s,
  fs,
  dftlen,
  dcval = NULL,
  fn = NULL,
  ifn = NULL,
  method = "linear",
  extrap = NULL
)
```

## Arguments

- X:

  Matrix of harmonic amplitudes (NaN for missing).

- f0s:

  Matrix whose second column is f0 in Hz, one row per row of `X`.

- fs:

  Sampling rate in Hz.

- dftlen:

  Number of bins of the full spectrum.

- dcval:

  Optional value at 0 Hz.

- fn, ifn:

  Optional transform and its inverse (default identity).

- method:

  `"linear"`, `"nearest"` or `"spline"`.

- extrap:

  `NULL` (the method's default), a fill value, or `"extrap"`.

## Value

A list with the matrix `X` and the frequency axis `F`.

## See also

Other interpolation helpers:
[`cvp_gen_analysis_times()`](https://humlab-speech.github.io/covarepr/reference/cvp_gen_analysis_times.md),
[`cvp_interp1_fixnan()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1_fixnan.md),
[`cvp_interp1ordered()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1ordered.md),
[`cvp_interp1td()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1td.md),
[`cvp_irregsampling2uniformsampling()`](https://humlab-speech.github.io/covarepr/reference/cvp_irregsampling2uniformsampling.md)
