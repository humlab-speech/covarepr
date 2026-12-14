# Sinusoidal parameters from the peaks of a spectrum

Rows of the result: frequency (Hz), amplitude, phase, harmonic number (0
here) and a flag (1: from a spectral peak); column 1 is the DC
component.

## Usage

``` r
cvp_spec_getsins(S, fs, zp = NULL, wintype = NULL)
```

## Arguments

- S:

  Complex spectrum, even length.

- fs:

  Sampling rate in Hz.

- zp, wintype:

  Optional bias correction, see `cvp_spec_fit_freq_amp`.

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
[`cvp_spec_getsins_f0()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins_f0.md)
