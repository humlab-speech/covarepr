# Number of peaks of a quasi-periodic signal (EGG helper)

Correlates the signal with a train of Gaussian-modulated pulses at the
period of `f0` and counts the peaks of the correlation above `seuil` of
its maximum (as COVAREP's `NombredePics`, including its one-sample lag
offset).

## Usage

``` r
cvp_nombredepics(s, f0, Fe, seuil, BW)
```

## Arguments

- s:

  Signal.

- f0:

  Fundamental frequency in Hz.

- Fe:

  Sampling rate in Hz.

- seuil:

  Peak threshold relative to the maximum.

- BW:

  Fractional bandwidth of the pulses.

## Value

Number of peaks.

## See also

Other EGG analysis:
[`cvp_ampos()`](https://humlab-speech.github.io/covarepr/reference/cvp_ampos.md),
[`cvp_cro()`](https://humlab-speech.github.io/covarepr/reference/cvp_cro.md),
[`cvp_decom()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom.md),
[`cvp_decom_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom_sig.md),
[`cvp_detectmult()`](https://humlab-speech.github.io/covarepr/reference/cvp_detectmult.md),
[`cvp_oq_egg()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg.md),
[`cvp_oq_egg_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg_sig.md),
[`cvp_peakdet()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakdet.md),
[`cvp_picdetect()`](https://humlab-speech.github.io/covarepr/reference/cvp_picdetect.md),
[`cvp_rim()`](https://humlab-speech.github.io/covarepr/reference/cvp_rim.md),
[`cvp_simp()`](https://humlab-speech.github.io/covarepr/reference/cvp_simp.md),
[`cvp_smoo()`](https://humlab-speech.github.io/covarepr/reference/cvp_smoo.md),
[`cvp_trimmer()`](https://humlab-speech.github.io/covarepr/reference/cvp_trimmer.md)
