# Minimum-phase spectra by the real cepstrum

Minimum-phase version of a spectrum with the same magnitude.
`hspec2minphaseloghspec` returns the log of the half spectrum,
`hspec2minphasehspec` the half spectrum, `spec2minphasespec` works on a
full spectrum.

## Usage

``` r
cvp_hspec2minphaseloghspec(X)

cvp_hspec2minphasehspec(X)

cvp_spec2minphasespec(X)
```

## Arguments

- X:

  Half spectrum (`hspec2*`) or full spectrum (`spec2*`), numeric or
  complex.

## Value

Complex vector; `cvp_spec2minphasespec` a list with `M` and its log
`lM`.
