# Relative phase shift (PD, RPS) of harmonics

Phase distortion or relative phase shift of the harmonic phases of each
frame, optionally after removing the minimum-phase vocal tract phase
estimated from the amplitude envelope. Harmonics a frame lacks get
random phase (R's generator; `set.seed` applies).

## Usage

``` r
cvp_phase_rpspd(frames, fs, opt = list())
```

## Arguments

- frames:

  A list of frames, each a list with `t` (time), `f0` (Hz) and `sins`, a
  matrix with rows frequency, amplitude and phase and the DC component
  in column 1.

- fs:

  Sampling rate in Hz.

- opt:

  List overriding the defaults `pd_vtf_rm = TRUE`, `dc_phase = 0` (`NA`:
  leave the DC phase), `polarity_inv = FALSE`, `pd_method = 1` (0
  instantaneous phase, 1 PD, 2 RPS), `harm2freq = FALSE` and
  `dftlen = 4096`. The `usemex` option is not needed.

## Value

A list with the phase matrix `PE` (one row per frame, wrapped), the
amplitude envelopes `AE` (`NULL` without `pd_vtf_rm`) and the options
used.

## Details

Based on Degottex et al. (2011); Degottex (2010); Tahon et al. (2012);
Saratxaga et al. (2009); Saratxaga et al. (2012); Koutsogiannaki et al.
(2014) .

## References

Degottex G (2010). *Glottal source and vocal-tract separation*. Ph.D.
thesis, Université Pierre et Marie Curie, Ircam, CNRS-UMR9912-STMS,
Paris, France.  
  
Degottex G, Röbel A, Rodet X (2011). “Function of phase-distortion for
glottal model estimation.” In *Proceedings of the IEEE International
Conference on Acoustics, Speech, and Signal Processing (ICASSP)*,
4608–4611.  
  
Koutsogiannaki M, Simantiraki O, Degottex G, Stylianou Y (2014). “The
importance of phase on voice quality assessment.” In *Proceedings of
Interspeech*.  
  
Saratxaga I, Hernaez I, Erro D, Navas E, Sanchez J (2009). “Simple
representation of signal phase for harmonic speech models.” *Electronics
Letters*, **45**(7), 381–383.  
  
Saratxaga I, Hernaez I, Pucher M, Sainz I (2012). “Perceptual importance
of the phase related information in speech.” In *Proceedings of
Interspeech*.  
  
Tahon M, Degottex G, Devillers L (2012). “Usual voice quality features
and glottal features for emotional valence detection.” In *Proceedings
of the International Conference on Speech Prosody*, 693–696.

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
[`cvp_polystab2()`](https://humlab-speech.github.io/covarepr/reference/cvp_polystab2.md)
