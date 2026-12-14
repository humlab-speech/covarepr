# Closing instants (GCI) from the closing-peak edges

For each peak interval the signal is resampled `resampC` times (spline)
and differentiated; the peak position is picked among several peaks by
`method` (0 highest, 1 first, 2 last, 3 barycentre, 4 flag for
exclusion).

## Usage

``` r
cvp_ampos(SIG, rims, resampC, Ts, method, propthresh)
```

## Arguments

- SIG:

  EGG signal.

- rims:

  Matrix from `cvp_cro`, or `NULL`.

- resampC:

  Resampling factor.

- Ts:

  Sampling period in seconds.

- method:

  Peak selection method.

- propthresh:

  Relative height for a secondary peak to count.

## Value

A list: `TGEI` (columns sample position, amplitude, time in s), `valid`
(2 if the cycle is flagged by method 4).

## See also

Other EGG analysis:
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
[`cvp_simp()`](https://humlab-speech.github.io/covarepr/reference/cvp_simp.md),
[`cvp_smoo()`](https://humlab-speech.github.io/covarepr/reference/cvp_smoo.md),
[`cvp_trimmer()`](https://humlab-speech.github.io/covarepr/reference/cvp_trimmer.md)
