# True envelope of a spectrum

Iterative cepstral smoothing (true envelope): the log amplitude is
replaced by the larger of itself and its cepstrally smoothed version
until the smoothed curve is within `prec` dB of the data. The result is
complex: `exp` of the transform of the cepstrum, i.e. the minimum-phase
envelope. The `winlen` argument of the MATLAB function (not implemented
there) is left out.

## Usage

``` r
cvp_env_te(
  S,
  order,
  mode = 513,
  maxit = 200,
  prec = 2,
  presmooth_factor = 2,
  gamma = NULL
)
```

## Arguments

- S:

  Full spectra, one per row (a column is one spectrum).

- order:

  Cepstral order.

- mode:

  Bit 1: smoothing window; bit 512: presmoothing of the ends.
  Default 513. An odd `dftlen` works only with `mode = 0` (COVAREP
  indexes `end/2`).

- maxit:

  Maximum number of iterations.

- prec:

  Precision in dB.

- presmooth_factor:

  Order divisor for the presmoothing.

- gamma:

  Optional generalised-log exponent (`NULL` is the plain log).

## Value

A list: `E` (half spectra, one row each), the cepstra `cc` of the rows
that did not converge, and the iteration count `n`.

## Details

Based on Röbel and Rodet (2005); Röbel and Rodet (2005); Röbel et al.
(2007); Imai (1983) .

## References

Imai S (1983). “Cepstral analysis synthesis on the mel frequency scale.”
In *Proceedings of the IEEE International Conference on Acoustics,
Speech, and Signal Processing (ICASSP)*, volume 8, 93–96.  
  
Röbel A, Rodet X (2005). “Efficient spectral envelope estimation and its
application to pitch shifting and envelope preservation.” In
*Proceedings of the International Conference on Digital Audio Effects
(DAFx)*, 30–35.  
  
Röbel A, Rodet X (2005). “Real time signal transposition with envelope
preservation in the phase vocoder.” In *Proceedings of the International
Computer Music Conference (ICMC)*.  
  
Röbel A, Villavicencio F, Rodet X (2007). “On cepstral and all-pole
based spectral envelope modeling with unknown model order.” *Pattern
Recognition Letters*, **28**(11).

## See also

Other spectral envelope estimation:
[`cvp_bandwidth2rootradius()`](https://humlab-speech.github.io/covarepr/reference/cvp_bandwidth2rootradius.md),
[`cvp_env_dap()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dap.md),
[`cvp_env_dce_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_mfa.md),
[`cvp_env_dce_sfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_sfa.md),
[`cvp_env_dli_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dli_mfa.md),
[`cvp_env_extrap_sins_dcny()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_extrap_sins_dcny.md),
[`cvp_env_interp()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_interp.md),
[`cvp_env_xlp_avs()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_xlp_avs.md),
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md),
[`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md),
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
