# Open quotient of each glottal cycle from an EGG signal (PEAKDET)

The closing instants are the peaks of the smoothed differentiated EGG
signal; the opening instants the minima of the derivative or the opening
peaks. Henrich et al.'s `peakdet` returns for each cycle the closing
times, the f0, the closing amplitude and open quotients by the
derivative (`Oq`, `OqS` smoothed) and by the opening-peak method
(`Oqval`, `OqvalS`).

## Usage

``` r
cvp_peakdet(SIG, FS, F0, smoothingstep, Method)
```

## Arguments

- SIG:

  EGG signal (vector).

- FS:

  Sampling rate in Hz.

- F0:

  F0 ceiling in Hz used to detect double closing peaks (e.g. 500).

- smoothingstep:

  Smoothing of the derivative (0 none; 1 to 3).

- Method:

  Handling of multiple closing peaks: 0 highest, 1 first, 2 last, 3
  barycentre.

## Value

A list with `results` (one row per cycle: start and end time of the
cycle in s, f0, closing amplitude, `Oq`, the smoothed minimum
derivative, `OqS`, `Oqval`, `OqvalS`), the smoothed derivative `SdSIG`,
`SIG` and the derivative `dSIG`.

## Details

Based on Mazaudon and Michaud (2008); Michaud (2004, 2004) .

## References

Mazaudon M, Michaud A (2008). “Tonal contrasts and initial consonants: a
case study of Tamang, a \`missing link' in tonogenesis.” *Phonetica*,
**65**(4), 231–256.  
  
Michaud A (2004). “Final consonants and glottalization: new perspectives
from Hanoi Vietnamese.” *Phonetica*, **61**(2–3), 119–146.  
  
Michaud A (2004). “A measurement from electroglottography: DECPA, and
its application in prosody.” In *Proceedings of Speech Prosody*,
633–636.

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
[`cvp_picdetect()`](https://humlab-speech.github.io/covarepr/reference/cvp_picdetect.md),
[`cvp_rim()`](https://humlab-speech.github.io/covarepr/reference/cvp_rim.md),
[`cvp_simp()`](https://humlab-speech.github.io/covarepr/reference/cvp_simp.md),
[`cvp_smoo()`](https://humlab-speech.github.io/covarepr/reference/cvp_smoo.md),
[`cvp_trimmer()`](https://humlab-speech.github.io/covarepr/reference/cvp_trimmer.md)
