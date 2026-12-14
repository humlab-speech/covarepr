# Harmonic model spectrum from sinusoidal parameters

Builds the full complex spectrum of the harmonic model from the first
harmonics (DC first), with the DC and the last harmonic given phase 0 or
pi. COVAREP quirk, kept: `hspec2spec` transposes a column with `'`, so
the returned spectrum is the complex conjugate of the one built from the
amplitudes and phases.

## Usage

``` r
cvp_sin2shm(sins, opt = list())
```

## Arguments

- sins:

  Matrix with rows frequency, amplitude and phase; the DC component
  first.

- opt:

  List overriding the defaults `nbh = Inf` (number of harmonics),
  `max_freq = 8000` (`NULL` or 0 for no limit), `prevpow2 = FALSE`
  (shorten to a power of two plus one) and `dc_extrap = 1` (0 keep the
  DC, 1 use \|M(2)\|; 2 needs `lin2db`/`db2lin`, which COVAREP lacks).

## Value

Complex vector of length `2 * nharm - 2`.

## See also

Other sinusoidal modelling:
[`cvp_ahm_air_analysis2()`](https://humlab-speech.github.io/covarepr/reference/cvp_ahm_air_analysis2.md),
[`cvp_get_optimal_winlen()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_optimal_winlen.md),
[`cvp_hm_synthesis4()`](https://humlab-speech.github.io/covarepr/reference/cvp_hm_synthesis4.md),
[`cvp_interp1_extrapbounds()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1_extrapbounds.md),
[`cvp_mainlobebw()`](https://humlab-speech.github.io/covarepr/reference/cvp_mainlobebw.md),
[`cvp_rd_msp()`](https://humlab-speech.github.io/covarepr/reference/cvp_rd_msp.md),
[`cvp_sin2sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin2sig.md),
[`cvp_sin_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_analysis.md),
[`cvp_sin_synthesis_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_synthesis_ola.md),
[`cvp_spec_fit_freq_amp()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_fit_freq_amp.md),
[`cvp_spec_getsins()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins.md),
[`cvp_spec_getsins_f0()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins_f0.md)
