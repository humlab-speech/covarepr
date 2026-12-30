# Wrapped normal parameters from angles

Mean direction and spread (standard deviation of the wrapped normal)
from the mean resultant vector of the angles.

## Usage

``` r
cvp_wrappednormestim(angles, dim = 1)
```

## Arguments

- angles:

  Angles in radians. A vector is one column, so it is averaged as a
  whole (MATLAB would leave a row vector unaveraged with `dim = 1`).

- dim:

  `1` average down the columns, `2` along the rows.

## Value

A list with `m` and `s`, one value per column (row).

## See also

Other spectrum and wrapped-normal utilities:
[`cvp_circmap()`](https://humlab-speech.github.io/covarepr/reference/cvp_circmap.md),
[`cvp_delay2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_delay2spec.md),
[`cvp_fwcep2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_fwcep2hspec.md),
[`cvp_hspec2fwcep()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2fwcep.md),
[`cvp_hspec2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2spec.md),
[`cvp_replacezeros()`](https://humlab-speech.github.io/covarepr/reference/cvp_replacezeros.md),
[`cvp_spec2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec2hspec.md),
[`cvp_spec_derivative()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_derivative.md),
[`cvp_wrappednormrnd()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormrnd.md)
