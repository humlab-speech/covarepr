# Frequency-warped (mel) cepstrum of half spectra

COVAREP's `hspec2fwcep` with the default mel warping: the magnitude of
each half spectrum is interpolated onto the mel grid, and the real
cepstrum of its logarithm is returned (the first coefficient as is, the
others doubled).

## Usage

``` r
cvp_hspec2fwcep(C, fs, order)
```

## Arguments

- C:

  Half spectra, complex, one per column (a vector is one spectrum);
  `dftlen = 2 * (nrow(C) - 1)`.

- fs:

  Sampling rate in Hz.

- order:

  Cepstral order, a whole number from 0 to `dftlen - 1`.

## Value

A real matrix of `order + 1` rows, one cepstrum per column.

## Details

Based on Degottex et al. (2014) (COVAREP `envelope/hspec2fwcep.m`).
Non-finite values are rejected with an error (MATLAB would propagate
NaN).

## References

Degottex G, Kane J, Drugman T, Raitio T, Scherer S (2014). “COVAREP – a
collaborative voice analysis repository for speech technologies.” In
*Proceedings of the IEEE International Conference on Acoustics, Speech
and Signal Processing (ICASSP)*, 960–964.
[doi:10.1109/ICASSP.2014.6853739](https://doi.org/10.1109/ICASSP.2014.6853739)
.

## See also

Other spectrum and wrapped-normal utilities:
[`cvp_circmap()`](https://humlab-speech.github.io/covarepr/reference/cvp_circmap.md),
[`cvp_delay2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_delay2spec.md),
[`cvp_fwcep2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_fwcep2hspec.md),
[`cvp_hspec2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2spec.md),
[`cvp_replacezeros()`](https://humlab-speech.github.io/covarepr/reference/cvp_replacezeros.md),
[`cvp_spec2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec2hspec.md),
[`cvp_spec_derivative()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_derivative.md),
[`cvp_wrappednormestim()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormestim.md),
[`cvp_wrappednormrnd()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormrnd.md)
