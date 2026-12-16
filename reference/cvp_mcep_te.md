# Mel cepstrum of the true envelope, as `COVAREP_feature_extraction`

The chain COVAREP uses for its MCEP features: the half spectra of the
sinusoidal frames go through `hspec2spec`, then `env_te` of order
`round(0.5 * fs / f0)` per frame (frames of equal order are processed
together), then `hspec2fwcep` of the conjugated envelope. The envelope
`E`, which the MATLAB script discards, is returned too.

## Usage

``` r
cvp_mcep_te(frames, fs, order = 24)
```

## Arguments

- frames:

  Frames from `cvp_sin_analysis(..., frames_keepspec = TRUE)$frames`
  (each with `S` and `f0`).

- fs:

  Sampling rate in Hz.

- order:

  Order of the mel cepstrum (default 24).

## Value

A list: `E` (one half-spectrum envelope per row, in frame order), `mcep`
(one row of `order + 1` coefficients per frame) and `te_order` (the
`env_te` order of each frame).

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
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md),
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
