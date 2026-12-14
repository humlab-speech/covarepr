# Open quotient from an EGG signal by thresholding

Open quotient of each glottal cycle from the level crossings of the EGG
signal (35 %, 50 % or the maximum slope of Howard), averaged over the
cycles of the frame.

## Usage

``` r
cvp_oq_egg(s, fs, f0 = NULL, method)
```

## Arguments

- s:

  EGG signal, a short frame.

- fs:

  Sampling rate in Hz.

- f0:

  `NULL` (estimate, range 80 to 1500 Hz), a single f0 or the range
  `c(f0min, f0max)`.

- method:

  `"35"`, `"50"` or `"howard"`.

## Value

A list with `Oq` (0 if undetermined) and `f0`.

## Details

Based on Henrich et al. (2004) .

## References

Henrich N, d'Alessandro C, Doval B, Castellengo M (2004). “On the use of
the derivative of electroglottographic signals for characterization of
nonpathological phonation.” *Journal of the Acoustical Society of
America*, **115**(3), 1321–1332.

## See also

Other EGG analysis:
[`cvp_ampos()`](https://humlab-speech.github.io/covarepr/reference/cvp_ampos.md),
[`cvp_cro()`](https://humlab-speech.github.io/covarepr/reference/cvp_cro.md),
[`cvp_decom()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom.md),
[`cvp_decom_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom_sig.md),
[`cvp_detectmult()`](https://humlab-speech.github.io/covarepr/reference/cvp_detectmult.md),
[`cvp_nombredepics()`](https://humlab-speech.github.io/covarepr/reference/cvp_nombredepics.md),
[`cvp_oq_egg_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg_sig.md),
[`cvp_peakdet()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakdet.md),
[`cvp_picdetect()`](https://humlab-speech.github.io/covarepr/reference/cvp_picdetect.md),
[`cvp_rim()`](https://humlab-speech.github.io/covarepr/reference/cvp_rim.md),
[`cvp_simp()`](https://humlab-speech.github.io/covarepr/reference/cvp_simp.md),
[`cvp_smoo()`](https://humlab-speech.github.io/covarepr/reference/cvp_smoo.md),
[`cvp_trimmer()`](https://humlab-speech.github.io/covarepr/reference/cvp_trimmer.md)
