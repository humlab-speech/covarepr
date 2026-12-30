# Spectrum of the time derivative

The factor `i * 2 * pi * f` on a `dftlen`-point spectrum. COVAREP
quirks, both reproduced: for even `dftlen` the half spectrum is
conjugated (`hspec2spec` transposes a column with `'`), so the factor is
`-i * 2 * pi * f` with a zero at Nyquist; for odd `dftlen` the mirrored
half is not conjugated.

## Usage

``` r
cvp_spec_derivative(dftlen, fs)
```

## Arguments

- dftlen:

  Number of bins.

- fs:

  Sampling rate in Hz.

## Value

A complex vector.

## See also

Other spectrum and wrapped-normal utilities:
[`cvp_circmap()`](https://humlab-speech.github.io/covarepr/reference/cvp_circmap.md),
[`cvp_delay2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_delay2spec.md),
[`cvp_fwcep2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_fwcep2hspec.md),
[`cvp_hspec2fwcep()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2fwcep.md),
[`cvp_hspec2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2spec.md),
[`cvp_replacezeros()`](https://humlab-speech.github.io/covarepr/reference/cvp_replacezeros.md),
[`cvp_spec2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec2hspec.md),
[`cvp_wrappednormestim()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormestim.md),
[`cvp_wrappednormrnd()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormrnd.md)
