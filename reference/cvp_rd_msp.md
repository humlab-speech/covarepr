# Rd estimate from sinusoidal frames (MSP)

For each frame builds the harmonic model (`cvp_sin2shm`), divides out
the LF model spectrum for a trial Rd and measures the phase-distortion
deviation of the minimum-phase-removed residual; Rd (0.3 to 2.5)
minimises it, by Brent's method or a grid of 0.1. The progress bar and
the unimplemented `gmodel = 2` are not ported.

## Usage

``` r
cvp_rd_msp(frames, fs, opt = list())
```

## Arguments

- frames:

  A list of frames, each a list with `t`, `f0` (Hz) and `sins` (rows
  frequency, amplitude, phase; DC first).

- fs:

  Sampling rate in Hz.

- opt:

  List with `search_method` (1 grid, 2 Brent; default 2).

## Value

Matrix with one row per frame: time, Rd and a quality
`1 - sqrt(err) / pi`.

## Details

Based on Fant (1995); Fant et al. (1985); Degottex et al. (2011);
Degottex et al. (2011); Degottex (2010) .

## References

Degottex G (2010). *Glottal source and vocal-tract separation*. Ph.D.
thesis, Université Pierre et Marie Curie, Ircam, CNRS-UMR9912-STMS,
Paris, France.  
  
Degottex G, Röbel A, Rodet X (2011). “Phase minimization for glottal
model estimation.” *IEEE Transactions on Audio, Speech, and Language
Processing*, **19**(5), 1080–1090.  
  
Degottex G, Röbel A, Rodet X (2011). “Function of phase-distortion for
glottal model estimation.” In *Proceedings of the IEEE International
Conference on Acoustics, Speech, and Signal Processing (ICASSP)*,
4608–4611.  
  
Fant G (1995). “The LF-model revisited. Transformations and frequency
domain analysis.” *STL-QPSR*, **36**(2–3), 119–156.  
  
Fant G, Liljencrants J, Lin Q (1985). “A four-parameter model of glottal
flow.” *STL-QPSR*, **4**, 1–13.

## See also

Other sinusoidal modelling:
[`cvp_ahm_air_analysis2()`](https://humlab-speech.github.io/covarepr/reference/cvp_ahm_air_analysis2.md),
[`cvp_get_optimal_winlen()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_optimal_winlen.md),
[`cvp_hm_synthesis4()`](https://humlab-speech.github.io/covarepr/reference/cvp_hm_synthesis4.md),
[`cvp_interp1_extrapbounds()`](https://humlab-speech.github.io/covarepr/reference/cvp_interp1_extrapbounds.md),
[`cvp_mainlobebw()`](https://humlab-speech.github.io/covarepr/reference/cvp_mainlobebw.md),
[`cvp_sin2shm()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin2shm.md),
[`cvp_sin2sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin2sig.md),
[`cvp_sin_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_analysis.md),
[`cvp_sin_synthesis_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_synthesis_ola.md),
[`cvp_spec_fit_freq_amp()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_fit_freq_amp.md),
[`cvp_spec_getsins()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins.md),
[`cvp_spec_getsins_f0()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins_f0.md)
