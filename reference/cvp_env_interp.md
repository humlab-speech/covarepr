# Spectral envelope from sinusoidal parameters

Interpolates the log amplitudes of the sinusoids onto the bins
`0 .. dftlen/2`. The track is mirrored around 0 Hz and Nyquist (five
points) before interpolating, as COVAREP does, so it needs at least five
components. The `interp1fn` option of the MATLAB function is not ported.

## Usage

``` r
cvp_env_interp(
  sins,
  fs,
  dftlen,
  extrap_dcny = 0,
  method = "linear",
  extrap = NULL
)
```

## Arguments

- sins:

  Matrix: row 1 frequencies in Hz, row 2 (complex) amplitudes.

- fs:

  Sampling rate in Hz.

- dftlen:

  Number of bins of the full spectrum.

- extrap_dcny:

  `0`/`FALSE` nothing; `TRUE` add a DC and Nyquist component; or two
  flags (DC, Nyquist).

- method:

  `"linear"`, `"nearest"` or `"spline"`.

- extrap:

  `NULL` (the method's default), a fill value, or `"extrap"`.

## Value

Column vector, the envelope (linear amplitude) at the bins.

## See also

Other spectral envelope estimation:
[`cvp_bandwidth2rootradius()`](https://humlab-speech.github.io/covarepr/reference/cvp_bandwidth2rootradius.md),
[`cvp_env_dap()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dap.md),
[`cvp_env_dce_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_mfa.md),
[`cvp_env_dce_sfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_sfa.md),
[`cvp_env_dli_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dli_mfa.md),
[`cvp_env_extrap_sins_dcny()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_extrap_sins_dcny.md),
[`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md),
[`cvp_env_xlp_avs()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_xlp_avs.md),
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md),
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md),
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
