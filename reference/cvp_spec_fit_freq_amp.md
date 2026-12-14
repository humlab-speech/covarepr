# Peak frequency and amplitude by parabolic interpolation of the log spectrum

Peak frequency and amplitude by parabolic interpolation of the log
spectrum

## Usage

``` r
cvp_spec_fit_freq_amp(S, fs, index, zp = NULL, wintype = NULL)
```

## Arguments

- S:

  Complex spectrum (full length).

- fs:

  Sampling rate in Hz.

- index:

  Bin (1-based) of the peak.

- zp:

  Optional zero-padding factor for the Abe and Smith bias correction.

- wintype:

  Window of the correction; only `2` (Hann). Needed when `zp` is given.

## Value

A list with `freq` (Hz), `amp` (linear) and the parabola `p`. COVAREP
quirk, kept: at the first and last bin `freq` is the bin index itself
and `amp` the log amplitude, and `p` is `NULL`.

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
[`cvp_spec_getsins()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins.md),
[`cvp_spec_getsins_f0()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins_f0.md)
