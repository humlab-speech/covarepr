# Spectrum from ARMA coefficients

Half spectrum of the transfer function `g * B(z) / A(z)`.

## Usage

``` r
cvp_gba2hspec(g, b = NULL, a = NULL, dftlen)
```

## Arguments

- g:

  Gain, linear.

- b, a:

  Numeric vectors, or matrices with one frame per row, of MA and AR
  coefficients; `NULL` or empty for none.

- dftlen:

  Length of the full spectrum.

## Value

A complex vector of `dftlen / 2 + 1` bins (`(dftlen - 1) / 2 + 1` for
odd `dftlen`), or a matrix with one row per frame.

## Details

With vectors `b` and `a` (either may be `NULL` for 1) one spectrum is
made. If `b` or `a` is a matrix, each row is one frame and `g` has one
value per frame. A single coefficient is a pure gain.

## See also

Other spectral analysis:
[`cvp_drugmanunwrapping()`](https://humlab-speech.github.io/covarepr/reference/cvp_drugmanunwrapping.md),
[`cvp_fcht()`](https://humlab-speech.github.io/covarepr/reference/cvp_fcht.md),
[`cvp_fchtgram()`](https://humlab-speech.github.io/covarepr/reference/cvp_fchtgram.md)
