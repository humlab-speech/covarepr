# Envelope from the derivative of the log amplitude (dLI-MFA)

Averages (Hamming-weighted) the frequency derivative of the interpolated
log amplitude over frames, integrates it, and fixes the level on the
centre frame between 0 and 4 kHz.

## Usage

``` r
cvp_env_dli_mfa(af, fs, dftlen, extrap_dcny = TRUE)
```

## Arguments

- af:

  A list of frames (each a list with a matrix `sins`).

- fs:

  Sampling rate in Hz.

- dftlen:

  Even number of bins of the full spectrum.

- extrap_dcny:

  Add DC and Nyquist components first.

## Value

The half-spectrum envelope (`dftlen / 2 + 1` values, linear amplitude).

## Details

Based on Degottex (2015) .

## References

Degottex G (2015). “A time regularization technique for discrete
spectral envelopes through frequency derivative.” *IEEE Signal
Processing Letters*, **22**(7), 978–982.

## See also

Other spectral envelope estimation:
[`cvp_bandwidth2rootradius()`](https://humlab-speech.github.io/covarepr/reference/cvp_bandwidth2rootradius.md),
[`cvp_env_dap()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dap.md),
[`cvp_env_dce_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_mfa.md),
[`cvp_env_dce_sfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_sfa.md),
[`cvp_env_extrap_sins_dcny()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_extrap_sins_dcny.md),
[`cvp_env_interp()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_interp.md),
[`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md),
[`cvp_env_xlp_avs()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_xlp_avs.md),
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md),
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md),
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
