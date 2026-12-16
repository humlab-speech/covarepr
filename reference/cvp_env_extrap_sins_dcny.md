# Add DC and Nyquist components to sinusoidal parameters

Drops components beyond Nyquist, then adds a DC component (and, with a
method, components up to Nyquist at the amplitude of the last one). Only
the matrix form of the MATLAB function is ported, not arrays of
structures.

## Usage

``` r
cvp_env_extrap_sins_dcny(sins, fs, method = 1, mf0 = NULL)
```

## Arguments

- sins:

  Matrix: row 1 frequencies in Hz, row 2 (complex) amplitudes (further
  rows are dropped).

- fs:

  Sampling rate in Hz.

- method:

  `0` extend with steps of `mf0`; `1` (default) spread the missing span
  evenly in steps of about `mf0`.

- mf0:

  Median frequency step; default the median spacing of `sins`.

## Value

The extended matrix with two rows.

## See also

Other spectral envelope estimation:
[`cvp_bandwidth2rootradius()`](https://humlab-speech.github.io/covarepr/reference/cvp_bandwidth2rootradius.md),
[`cvp_env_dap()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dap.md),
[`cvp_env_dce_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_mfa.md),
[`cvp_env_dce_sfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_sfa.md),
[`cvp_env_dli_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dli_mfa.md),
[`cvp_env_interp()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_interp.md),
[`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md),
[`cvp_env_xlp_avs()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_xlp_avs.md),
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md),
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md),
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
