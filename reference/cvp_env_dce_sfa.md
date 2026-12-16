# Discrete cepstrum envelope from sinusoids (single frame)

Regularised weighted least-squares fit of a cepstrum to the log
amplitudes of the sinusoids (DCE-SFA). The frequency-`scale` option is
not ported (it fails in COVAREP).

## Usage

``` r
cvp_env_dce_sfa(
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

  A frame: a list with a matrix `sins` (row 1 frequencies in Hz, row 2
  amplitudes, possibly complex).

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

  Regularisation (default 0.035).

- dftlen:

  Length of the transform for `E`.

## Value

A list with the cepstrum `cc` (length `order + 1`) and the half-spectrum
`E`.

## Details

Based on Galas and Rodet (1991); Campedel-Oudot et al. (2001) .

## References

Campedel-Oudot M, Cappé O, Moulines E (2001). “Estimation of the
spectral envelope of voiced sounds using a penalized likelihood
approach.” *IEEE Transactions on Speech and Audio Processing*, **9**(5),
469–481.  
  
Galas T, Rodet X (1991). “Generalized discrete cepstral analysis for
deconvolution of source-filter system with discrete spectra.” In *IEEE
Workshop on Applications of Signal Processing to Audio and Acoustics*,
71–72.

## See also

Other spectral envelope estimation:
[`cvp_bandwidth2rootradius()`](https://humlab-speech.github.io/covarepr/reference/cvp_bandwidth2rootradius.md),
[`cvp_env_dap()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dap.md),
[`cvp_env_dce_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_mfa.md),
[`cvp_env_dli_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dli_mfa.md),
[`cvp_env_extrap_sins_dcny()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_extrap_sins_dcny.md),
[`cvp_env_interp()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_interp.md),
[`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md),
[`cvp_env_xlp_avs()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_xlp_avs.md),
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md),
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md),
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
