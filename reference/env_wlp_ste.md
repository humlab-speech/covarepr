# Weighted linear prediction with short-time energy weighting

`env_wlp_ste` weights the prediction error by the short-time energy of
the signal over `m` samples delayed `k` samples (STE-WLP).
`env_swlp_ste` is the stabilised variant (SWLP) whose weights cannot
increase the error faster than the energy. An all-zero `s` is replaced
by `eps` times normal noise, as in COVAREP (R's generator; `set.seed`
applies).

## Usage

``` r
cvp_env_wlp_ste(s, p, m = NULL, k = 1)

cvp_env_swlp_ste(s, p, m = NULL, k = 1)
```

## Arguments

- s:

  Signal segment (vector).

- p:

  Prediction order.

- m:

  Length of the energy window (default `p`).

- k:

  Delay of the window in samples (default 1).

## Value

A list with the polynomial `A` (leading 1) and the weights `w`.

## Details

Based on Ma et al. (1993); Magi et al. (2009); Pohjalainen et al. (2009)
.

## References

Ma C, Kamp Y, Willems LF (1993). “Robust signal selection for linear
prediction analysis of voiced speech.” *Speech Communication*,
**12**(1), 69–81.  
  
Magi C, Pohjalainen J, Bäckström T, Alku P (2009). “Stabilised weighted
linear prediction.” *Speech Communication*, **51**(5), 401–411.  
  
Pohjalainen J, Kallasjoki H, Palomäki KJ, Kurimo M, Alku P (2009).
“Weighted linear prediction for speech analysis in noisy conditions.” In
*Proceedings of Interspeech*, 1315–1318.
