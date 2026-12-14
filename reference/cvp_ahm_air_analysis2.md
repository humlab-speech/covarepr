# Adaptive harmonic model analysis with iterative refinement of f0 (aHM-AIR)

Refines an f0 curve by repeated least-squares fits of an adaptive
quasi-harmonic model, increasing the number of harmonics as the f0 error
shrinks, then (by default) runs a final adaptive harmonic analysis
(`cvp_sin_analysis`). Debug output, the progress bar and
`fmapin`/`fmapout` are not ported.

## Usage

``` r
cvp_ahm_air_analysis2(wav, fs, f0sin, opt = list())
```

## Arguments

- wav:

  Signal (vector).

- fs:

  Sampling rate in Hz.

- f0sin:

  Matrix with times in column 1 and f0 in column 2 (positive
  everywhere).

- opt:

  List overriding the defaults `win_durnbper = 3`, `win_ls_marg = 0.1`,
  `win_fn = "blackman"` (or a function of the length),
  `use_f0time = FALSE`, `nbat = 1`, `maxit = 24`, `Kimin = 4`,
  `Kimax = 12`, `f0min = 50`, `f0max = 2000`, `df0 = 20`,
  `f0_prec = 0.1`, `snr_prec = 0.1` and `do_final_ahm_step = TRUE`.

## Value

A list with the refined f0 curve `f0sout` (times and f0), `frames` and
`opt`. Without the final step each frame holds `t`, `winlen`, `Hmax`,
`H`, `RCN`, `f0` and `sin` (rows frequency, amplitude, phase, harmonic
number).

## Details

Based on Degottex and Stylianou (2013); Degottex and Stylianou (2012) .

## References

Degottex G, Stylianou Y (2012). “A full-band adaptive harmonic
representation of speech.” In *Proceedings of Interspeech*.  
  
Degottex G, Stylianou Y (2013). “Analysis and synthesis of speech using
an adaptive full-band harmonic model.” *IEEE Transactions on Audio,
Speech, and Language Processing*, **21**(10), 2085–2095.

## See also

Other sinusoidal modelling:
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
[`cvp_spec_getsins()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins.md),
[`cvp_spec_getsins_f0()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins_f0.md)
