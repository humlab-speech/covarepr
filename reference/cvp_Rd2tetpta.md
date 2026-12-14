# Rd to the LF timing parameters

Maps the voice quality parameter Rd to the relative times `te`, `tp` and
`ta` of the Liljencrants-Fant model (Fant 1995 regression).

## Usage

``` r
cvp_Rd2tetpta(Rd)
```

## Arguments

- Rd:

  Numeric vector.

## Value

A list with `te`, `tp` and `ta`, relative to the period.

## Details

Based on Fant (1995) .

## References

Fant G (1995). “The LF-model revisited. Transformations and frequency
domain analysis.” *STL-QPSR*, **36**(2–3), 119–156.

## See also

Other glottal flow models:
[`cvp_gfm_spec_lf()`](https://humlab-speech.github.io/covarepr/reference/cvp_gfm_spec_lf.md)
