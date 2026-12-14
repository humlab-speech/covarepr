# Merge multiple closing peaks of a cycle into one

Merge multiple closing peaks of a cycle into one

## Usage

``` r
cvp_simp(TGEI, doublepeaks, method)
```

## Arguments

- TGEI:

  Matrix from `cvp_ampos`.

- doublepeaks:

  Codes from `cvp_detectmult`.

- method:

  Selection method (0 highest, 1 first, 2 last, 3 barycentre). Method 4
  only works when a previous cycle left a selection behind (as in
  COVAREP, which then reuses it); otherwise it is an error.

## Value

A list with `simppeak` (columns time in s, amplitude) and `BUND`, the
number of peaks merged per multiple cycle.

## See also

Other EGG analysis:
[`cvp_ampos()`](https://humlab-speech.github.io/covarepr/reference/cvp_ampos.md),
[`cvp_cro()`](https://humlab-speech.github.io/covarepr/reference/cvp_cro.md),
[`cvp_decom()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom.md),
[`cvp_decom_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom_sig.md),
[`cvp_detectmult()`](https://humlab-speech.github.io/covarepr/reference/cvp_detectmult.md),
[`cvp_nombredepics()`](https://humlab-speech.github.io/covarepr/reference/cvp_nombredepics.md),
[`cvp_oq_egg()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg.md),
[`cvp_oq_egg_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg_sig.md),
[`cvp_peakdet()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakdet.md),
[`cvp_picdetect()`](https://humlab-speech.github.io/covarepr/reference/cvp_picdetect.md),
[`cvp_rim()`](https://humlab-speech.github.io/covarepr/reference/cvp_rim.md),
[`cvp_smoo()`](https://humlab-speech.github.io/covarepr/reference/cvp_smoo.md),
[`cvp_trimmer()`](https://humlab-speech.github.io/covarepr/reference/cvp_trimmer.md)
