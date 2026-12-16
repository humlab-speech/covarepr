# Discrete cepstrum envelope from sinusoids of several frames

Multi-frame analysis (DCE-MFA): one cepstrum for all frames with a
log-energy correction per frame, iterated until the error improves by
less than 0.1%. The frequency-`scale` option is not ported.

## Usage

``` r
cvp_env_dce_mfa(
  af,
  fs,
  order,
  extrap_dcny = TRUE,
  scale = NULL,
  Bw = NULL,
  lr = NULL,
  dftlen = 4096
)
```

## Arguments

- af:

  A list of frames (each a list with a matrix `sins`).

- fs:

  Sampling rate in Hz.

- order:

  Cepstral order.

- extrap_dcny:

  Add DC and Nyquist components first (`cvp_env_extrap_sins_dcny`).

- scale:

  Must be `NULL`.

- Bw:

  Gaussian weight width in Hz (default `2000 * fs / 16000`).

- lr:

  Regularisation (default 0).

- dftlen:

  Length of the transform for `E`.

## Value

A list: the cepstrum `cc`, the log-energy corrections `Dk`, the
half-spectrum `E` and `a`, the corrected log amplitudes of each frame.

## Details

Based on Shiga and King (2003); Campedel-Oudot et al. (2001) .

## References

Campedel-Oudot M, Cappé O, Moulines E (2001). “Estimation of the
spectral envelope of voiced sounds using a penalized likelihood
approach.” *IEEE Transactions on Speech and Audio Processing*, **9**(5),
469–481.  
  
Shiga Y, King S (2003). “Estimation of voice source and vocal tract
characteristics based on multi-frame analysis.” In *Proceedings of
Eurospeech*.

## See also

Other spectral envelope estimation:
[`cvp_bandwidth2rootradius()`](https://humlab-speech.github.io/covarepr/reference/cvp_bandwidth2rootradius.md),
[`cvp_env_dap()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dap.md),
[`cvp_env_dce_sfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_sfa.md),
[`cvp_env_dli_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dli_mfa.md),
[`cvp_env_extrap_sins_dcny()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_extrap_sins_dcny.md),
[`cvp_env_interp()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_interp.md),
[`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md),
[`cvp_env_xlp_avs()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_xlp_avs.md),
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md),
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md),
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
