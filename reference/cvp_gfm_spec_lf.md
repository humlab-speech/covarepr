# Spectrum of the LF glottal flow derivative

Analytic spectrum of the Liljencrants-Fant model at the frequencies `f`
(Fant 1985, Doval et al. 2006). Do not include 0 Hz in `f`: the formula
divides by zero there.

## Usage

``` r
cvp_gfm_spec_lf(f, fs, T0, Ee, te, tp, ta)
```

## Arguments

- f:

  Frequencies in Hz.

- fs:

  Sampling rate in Hz (scales the result).

- T0:

  Period in seconds.

- Ee:

  Excitation strength.

- te, tp, ta:

  Relative times of the model (see `cvp_Rd2tetpta`).

## Value

A complex vector, one value per `f`.

## Details

Based on Fant et al. (1985) .

## References

Fant G, Liljencrants J, Lin Q (1985). “A four-parameter model of glottal
flow.” *STL-QPSR*, **4**, 1–13.

## See also

Other glottal flow models:
[`cvp_Rd2tetpta()`](https://humlab-speech.github.io/covarepr/reference/cvp_Rd2tetpta.md)
