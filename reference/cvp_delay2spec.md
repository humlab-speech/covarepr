# Spectrum of a time delay

The complex factor that delays a signal by `delay` samples, on `dftlen`
bins in FFT order (the bin at Nyquist of an even length is the sign of
its real part).

## Usage

``` r
cvp_delay2spec(delay, dftlen)
```

## Arguments

- delay:

  Delay in samples, a single number.

- dftlen:

  Number of bins.

## Value

A complex vector of length `dftlen`.

## See also

Other spectrum and wrapped-normal utilities:
[`cvp_circmap()`](https://humlab-speech.github.io/covarepr/reference/cvp_circmap.md),
[`cvp_fwcep2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_fwcep2hspec.md),
[`cvp_hspec2fwcep()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2fwcep.md),
[`cvp_hspec2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2spec.md),
[`cvp_replacezeros()`](https://humlab-speech.github.io/covarepr/reference/cvp_replacezeros.md),
[`cvp_spec2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec2hspec.md),
[`cvp_spec_derivative()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_derivative.md),
[`cvp_wrappednormestim()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormestim.md),
[`cvp_wrappednormrnd()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormrnd.md)
