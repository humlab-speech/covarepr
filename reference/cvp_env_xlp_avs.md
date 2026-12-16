# Linear prediction weighted by the average magnitude of the signal (AVS-XLP)

Based on Pohjalainen et al. (2010); Keronen et al. (2011) .

## Usage

``` r
cvp_env_xlp_avs(s, p, m = NULL)
```

## Arguments

- s:

  Signal segment (vector); all zeros is replaced by `eps` times normal
  noise.

- p:

  Prediction order.

- m:

  Length of the recursive average (default `p`).

## Value

A list with the polynomial `A` (leading 1) and the
`(p + 1)`-by-`(N + p)` weights `Z`.

## References

Keronen S, Pohjalainen J, Alku P, Kurimo M (2011). “Noise robust feature
extraction based on extended weighted linear prediction in LVCSR.” In
*Proceedings of Interspeech*.  
  
Pohjalainen J, Saeidi R, Kinnunen T, Alku P (2010). “Extended weighted
linear prediction (XLP) analysis of speech and its application to
speaker verification in adverse conditions.” In *Proceedings of
Interspeech*.

## See also

Other spectral envelope estimation:
[`cvp_bandwidth2rootradius()`](https://humlab-speech.github.io/covarepr/reference/cvp_bandwidth2rootradius.md),
[`cvp_env_dap()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dap.md),
[`cvp_env_dce_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_mfa.md),
[`cvp_env_dce_sfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_sfa.md),
[`cvp_env_dli_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dli_mfa.md),
[`cvp_env_extrap_sins_dcny()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_extrap_sins_dcny.md),
[`cvp_env_interp()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_interp.md),
[`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md),
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md),
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md),
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
