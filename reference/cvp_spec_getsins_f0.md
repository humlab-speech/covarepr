# Sinusoidal parameters of a harmonic spectrum with a known f0

Samples the spectrum at the harmonics of `f0`; harmonics within half an
f0 of a (quadratically interpolated) spectral peak take the peak's
frequency and amplitude and a flag of 1. Rows: frequency, amplitude,
phase, harmonic number, flag; column 1 is the DC component.

## Usage

``` r
cvp_spec_getsins_f0(S, fs, f0, max_h = NULL)
```

## Arguments

- S:

  Complex spectrum, even length.

- fs:

  Sampling rate in Hz.

- f0:

  Fundamental frequency in Hz.

- max_h:

  Largest harmonic number (default: all below Nyquist).

## Value

A 5-row matrix, DC first.

## See also

Other sinusoidal modelling:
[`cvp_ahm_air_analysis2()`](https://humlab-speech.github.io/covarepr/reference/cvp_ahm_air_analysis2.md),
[`cvp_get_optimal_winlen()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_optimal_winlen.md),
[`cvp_hm_synthesis4()`](https://humlab-speech.github.io/covarepr/reference/cvp_hm_synthesis4.md),
[`cvp_interp1_extrapbounds()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1_extrapbounds.md),
[`cvp_mainlobebw()`](https://humlab-speech.github.io/covarepr/reference/cvp_mainlobebw.md),
[`cvp_rd_msp()`](https://humlab-speech.github.io/covarepr/reference/cvp_rd_msp.md),
[`cvp_sin2shm()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin2shm.md),
[`cvp_sin2sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin2sig.md),
[`cvp_sin_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_analysis.md),
[`cvp_sin_synthesis_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_synthesis_ola.md),
[`cvp_spec_fit_freq_amp()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_fit_freq_amp.md),
[`cvp_spec_getsins()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins.md)
