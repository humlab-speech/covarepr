# Harmonic synthesis with interpolated amplitude and phase tracks

Resynthesises a signal from frames of harmonic parameters: the f0 curve
is spline-interpolated and integrated, and for each harmonic the
amplitude is interpolated linearly (log scale) and the phase (relative
to the integrated f0) by a complex spline. Harmonics above Nyquist are
not synthesised. The `usemex` option (linear interpolation) is not
ported.

## Usage

``` r
cvp_hm_synthesis4(frames, wavlen, fs, opt = list())
```

## Arguments

- frames:

  List of frames, each a list with `t`, `f0` and `sins` (rows frequency,
  amplitude, phase; DC first; `NULL` or empty for a frame without
  parameters).

- wavlen:

  Length of the output in samples.

- fs:

  Sampling rate in Hz.

- opt:

  List with `syn_dc` (default `TRUE`: synthesise the DC component).

## Value

A list with `syn`, `fs` and `opt`.

## Details

Based on Degottex and Stylianou (2013) .

## References

Degottex G, Stylianou Y (2013). “Analysis and synthesis of speech using
an adaptive full-band harmonic model.” *IEEE Transactions on Audio,
Speech, and Language Processing*, **21**(10), 2085–2095.

## See also

Other sinusoidal modelling:
[`cvp_ahm_air_analysis2()`](https://humlab-speech.github.io/covarepr/reference/cvp_ahm_air_analysis2.md),
[`cvp_get_optimal_winlen()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_optimal_winlen.md),
[`cvp_interp1_extrapbounds()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1_extrapbounds.md),
[`cvp_mainlobebw()`](https://humlab-speech.github.io/covarepr/reference/cvp_mainlobebw.md),
[`cvp_rd_msp()`](https://humlab-speech.github.io/covarepr/reference/cvp_rd_msp.md),
[`cvp_sin2shm()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin2shm.md),
[`cvp_sin2sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin2sig.md),
[`cvp_sin_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_analysis.md),
[`cvp_sin_synthesis_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_synthesis_ola.md),
[`cvp_spec_fit_freq_amp()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_fit_freq_amp.md),
[`cvp_spec_getsins()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins.md),
[`cvp_spec_getsins_f0()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins_f0.md)
