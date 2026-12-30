# Full spectra from half spectra

COVAREP's `hspec2spec`: appends the conjugated mirror image to half
spectra, giving full (Hermitian) spectra.

## Usage

``` r
cvp_hspec2spec(hS, has_nyquist = TRUE)
```

## Arguments

- hS:

  Half spectra, one per row (a vector is one spectrum), complex.

- has_nyquist:

  `TRUE` (default) if the last bin is the Nyquist bin (even full length
  `2 * (n - 1)`), `FALSE` for an odd full length `2 * n - 1`.

## Value

A complex matrix, one full spectrum per row.

## Details

Based on Degottex et al. (2014) (COVAREP `misc/hspec2spec.m`).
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
[`cvp_fwcep2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_fwcep2hspec.md),
[`cvp_hspec2fwcep()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2fwcep.md),
[`cvp_replacezeros()`](https://humlab-speech.github.io/covarepr/reference/cvp_replacezeros.md),
[`cvp_spec2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec2hspec.md),
[`cvp_spec_derivative()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_derivative.md),
[`cvp_wrappednormestim()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormestim.md),
[`cvp_wrappednormrnd()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormrnd.md)
