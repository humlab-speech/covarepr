# Open quotient of an EGG signal by thresholding, frame by frame

Open quotient of an EGG signal by thresholding, frame by frame

## Usage

``` r
cvp_oq_egg_sig(s, fs, f0 = NULL, method)
```

## Arguments

- s:

  EGG signal.

- fs:

  Sampling rate in Hz.

- f0:

  `NULL` or the argument of `cvp_oq_egg`, the same for every frame.

- method:

  `"35"`, `"50"` or `"howard"`.

## Value

A list with `Oq`, `f0` and the frame centres `atimes` (s).

## See also

Other EGG analysis:
[`cvp_ampos()`](https://humlab-speech.github.io/covarepr/reference/cvp_ampos.md),
[`cvp_cro()`](https://humlab-speech.github.io/covarepr/reference/cvp_cro.md),
[`cvp_decom()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom.md),
[`cvp_decom_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom_sig.md),
[`cvp_detectmult()`](https://humlab-speech.github.io/covarepr/reference/cvp_detectmult.md),
[`cvp_nombredepics()`](https://humlab-speech.github.io/covarepr/reference/cvp_nombredepics.md),
[`cvp_oq_egg()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg.md),
[`cvp_peakdet()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakdet.md),
[`cvp_picdetect()`](https://humlab-speech.github.io/covarepr/reference/cvp_picdetect.md),
[`cvp_rim()`](https://humlab-speech.github.io/covarepr/reference/cvp_rim.md),
[`cvp_simp()`](https://humlab-speech.github.io/covarepr/reference/cvp_simp.md),
[`cvp_smoo()`](https://humlab-speech.github.io/covarepr/reference/cvp_smoo.md),
[`cvp_trimmer()`](https://humlab-speech.github.io/covarepr/reference/cvp_trimmer.md)
