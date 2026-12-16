# Move the roots of a polynomial inside a circle

Roots with modulus above `modmax` are put on the circle of radius
`modmax` (same angle), and the polynomial is rebuilt from the roots in
Leja order. Stable polynomials are returned unchanged. Unlike COVAREP,
which needs a `leja` function it does not contain (MATLAB fails for any
unstable input), this works for every input, so only the stable case is
checked against MATLAB. Roots come from `polyroot`.

## Usage

``` r
cvp_polystab2(a, modmax = 1)
```

## Arguments

- a:

  Polynomial coefficients (descending powers, leading nonzero first).

- modmax:

  Largest root modulus.

## Value

Column vector of coefficients.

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
[`cvp_env_xlp_avs()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_xlp_avs.md),
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md),
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md)
