# Half spectrum from a frequency-warped (mel) cepstrum

COVAREP's `fwcep2hspec` with the default mel warping: the inverse of
[`cvp_hspec2fwcep()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2fwcep.md)
up to the magnitude (the phase is not kept).

## Usage

``` r
cvp_fwcep2hspec(fwcep, fs, dftlen)
```

## Arguments

- fwcep:

  Cepstral coefficients (numeric vector).

- fs:

  Sampling rate in Hz.

- dftlen:

  Length of the full spectrum (even whole number).

## Value

Numeric vector of the `dftlen / 2 + 1` magnitudes of the half spectrum.

## Details

Based on Degottex et al. (2014) (COVAREP `envelope/fwcep2hspec.m`).
Non-finite values are rejected with an error (MATLAB would propagate
them).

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
[`cvp_hspec2fwcep()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2fwcep.md),
[`cvp_hspec2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2spec.md),
[`cvp_replacezeros()`](https://humlab-speech.github.io/covarepr/reference/cvp_replacezeros.md),
[`cvp_spec2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec2hspec.md),
[`cvp_spec_derivative()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_derivative.md),
[`cvp_wrappednormestim()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormestim.md),
[`cvp_wrappednormrnd()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormrnd.md)
