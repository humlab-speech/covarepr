# Open quotient of an EGG signal by DECOM, frame by frame

20 ms frames every 5 ms minus one sample (a COVAREP quirk). With an f0
curve each frame uses the nearest f0.

## Usage

``` r
cvp_decom_sig(s, fs, f0s = NULL, method = NULL)
```

## Arguments

- s:

  EGG signal.

- fs:

  Sampling rate in Hz.

- f0s:

  `NULL`, or a matrix of times and f0.

- method:

  See `cvp_decom`.

## Value

A list with `Oq`, `f0`, `npicferm`, `npicouver` and the frame centres
`atimes` (s).

## See also

Other EGG analysis:
[`cvp_ampos()`](https://humlab-speech.github.io/covarepr/reference/cvp_ampos.md),
[`cvp_cro()`](https://humlab-speech.github.io/covarepr/reference/cvp_cro.md),
[`cvp_decom()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom.md),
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
