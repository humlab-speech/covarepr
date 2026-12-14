# Sinusoidal analysis

Analyses a signal frame by frame (centres at `f0s[, 1]`) with a window
of a few periods: by least squares on a harmonic or quasi-harmonic (or
adaptive harmonic) basis, or by picking the peaks of the windowed
spectrum. Optionally resynthesises by overlap-add. The
`fmapin`/`fmapout` entries, the progress bar, `debug` output and the
spectrogram plot are not ported.

## Usage

``` r
cvp_sin_analysis(wav, fs, f0s, opt = list())
```

## Arguments

- wav:

  Signal (vector).

- fs:

  Sampling rate in Hz.

- f0s:

  Matrix: analysis times in column 1, f0 in column 2 (a single column of
  times allows only the non-harmonic peak picking).

- opt:

  List overriding the defaults: `win_durf0sync = TRUE`,
  `win_durnbper = 3`, `win_dur = 0.03`, `win_fn = "blackman"` (or
  "hamming", "hann", "hanning", or a function of the length),
  `win_dropoutside = TRUE`, `fharmonic = TRUE`, `fquasiharm = FALSE`,
  `fadapted = FALSE`, `use_ls = TRUE`, `win_ls_marg = 0.1`,
  `normstr = "sum(win)"` (R expression in `win`), `dftlen = NULL`,
  `osf = 2`, `frames_keepspec = FALSE`, `funique = TRUE`,
  `resyn = FALSE`.

## Value

A list: `frames` (each a list with `t`, `f0`, `winlen`, `dftlen`,
`sins`, and `RCN` for least squares, `S` with `frames_keepspec`, `SNR`
with `resyn`), `syn` (the resynthesis or `NULL`) and `opt`.

## Details

Based on McAulay and Quatieri (1986); Stylianou (1996); Pantazis et al.
(2010); Pantazis et al. (2010); Degottex and Stylianou (2013) .

## References

Degottex G, Stylianou Y (2013). “Analysis and synthesis of speech using
an adaptive full-band harmonic model.” *IEEE Transactions on Audio,
Speech, and Language Processing*, **21**(10), 2085–2095.  
  
McAulay RJ, Quatieri TF (1986). “Speech analysis/synthesis based on a
sinusoidal representation.” *IEEE Transactions on Acoustics, Speech, and
Signal Processing*, **34**(4), 744–754.  
  
Pantazis Y, Rosec O, Stylianou Y (2010). “Iterative estimation of
sinusoidal signal parameters.” *IEEE Signal Processing Letters*,
**17**(5), 461–464.  
  
Pantazis Y, Rosec O, Stylianou Y (2010). “Adaptive AM-FM signal
decomposition with application to speech analysis.” *IEEE Transactions
on Audio, Speech, and Language Processing*, **19**(2), 290–300.  
  
Stylianou Y (1996). *Harmonic plus noise models for speech, combined
with statistical methods, for speech and speaker modification*. Ph.D.
thesis, Télécom Paris.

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
[`cvp_sin_synthesis_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_synthesis_ola.md),
[`cvp_spec_fit_freq_amp()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_fit_freq_amp.md),
[`cvp_spec_getsins()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins.md),
[`cvp_spec_getsins_f0()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins_f0.md)
