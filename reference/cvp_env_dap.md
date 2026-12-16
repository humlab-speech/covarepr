# Discrete all-pole (DAP) envelope

Fits an all-pole model to the sinusoidal peaks by iterating the
Itakura-Saito criterion (Eq. 14 in El-Jaroudi and Makhoul). The
Leja-ordered stabilisation with `minbw` uses `cvp_polystab2`, which
MATLAB cannot run when it has to move a root, so results with `minbw`
have no MATLAB reference. The debug plots are not ported.

## Usage

``` r
cvp_env_dap(sins, fs, order, dftlen = 4096, opt = list())
```

## Arguments

- sins:

  Matrix: row 1 frequencies in Hz, row 2 (complex) amplitudes.

- fs:

  Sampling rate in Hz.

- order:

  AR order.

- dftlen:

  Length of the full spectrum for `E`.

- opt:

  List overriding the defaults `maxit = 50`, `alpha = 0.5`,
  `dISthresh = 10e-7` and `minbw = NULL` (minimum pole bandwidth in Hz).

## Value

A list with the gain `g`, the AR polynomial `a` (leading 1) and the half
spectrum `E`.

## Details

Based on El-Jaroudi and Makhoul (1991) .

## References

El-Jaroudi A, Makhoul J (1991). “Discrete all-pole modeling.” *IEEE
Transactions on Signal Processing*, **39**(2), 411–423.

## See also

Other spectral envelope estimation:
[`cvp_bandwidth2rootradius()`](https://humlab-speech.github.io/covarepr/reference/cvp_bandwidth2rootradius.md),
[`cvp_env_dce_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_mfa.md),
[`cvp_env_dce_sfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_sfa.md),
[`cvp_env_dli_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dli_mfa.md),
[`cvp_env_extrap_sins_dcny()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_extrap_sins_dcny.md),
[`cvp_env_interp()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_interp.md),
[`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md),
[`cvp_env_xlp_avs()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_xlp_avs.md),
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md),
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md),
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
