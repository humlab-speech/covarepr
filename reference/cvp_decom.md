# Open quotient from an EGG signal by decomposition (DECOM)

Open quotient of the glottal cycle from the positive and negative parts
of the differentiated EGG signal, by their cross-correlation (Henrich et
al.). COVAREP quirk, kept: without `f0` the range limits are NaN, so the
plausibility check of the estimated f0 never rejects.

## Usage

``` r
cvp_decom(s, fs, f0 = NULL, method = NULL)
```

## Arguments

- s:

  EGG (differentiated) signal, a short frame.

- fs:

  Sampling rate in Hz.

- f0:

  `NULL` (estimate), a single f0 in Hz or the range `c(f0min, f0max)`.

- method:

  `"max"` (default), `"first"` or `"last"`: which cross-correlation peak
  gives the closing instant.

## Value

A list with `Oq` (0 if undetermined), `f0`, and the numbers of closing
and opening peaks (`npicferm`, `npicouver`; -1 if not computed).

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
[`cvp_decom_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom_sig.md),
[`cvp_detectmult()`](https://humlab-speech.github.io/covarepr/reference/cvp_detectmult.md),
[`cvp_nombredepics()`](https://humlab-speech.github.io/covarepr/reference/cvp_nombredepics.md),
[`cvp_oq_egg()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg.md),
[`cvp_oq_egg_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg_sig.md),
[`cvp_peakdet()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakdet.md),
[`cvp_picdetect()`](https://humlab-speech.github.io/covarepr/reference/cvp_picdetect.md),
[`cvp_rim()`](https://humlab-speech.github.io/covarepr/reference/cvp_rim.md),
[`cvp_simp()`](https://humlab-speech.github.io/covarepr/reference/cvp_simp.md),
[`cvp_smoo()`](https://humlab-speech.github.io/covarepr/reference/cvp_smoo.md),
[`cvp_trimmer()`](https://humlab-speech.github.io/covarepr/reference/cvp_trimmer.md)
