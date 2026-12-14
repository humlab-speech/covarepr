# Voice quality measures

This vignette computes voice quality measures that need the glottal flow
or the linear prediction residual. Prepare the signal as in
[`vignette("covarepr")`](https://humlab-speech.github.io/covarepr/articles/covarepr.md).

``` r

smp <- readRDS(system.file("extdata", "speech_sample.rds", package = "covarepr"))
fs <- smp$fs
speech <- cvp_polarity_reskew(smp$wave, fs) * smp$wave
pitch <- cvp_pitch_srh(speech, fs, f0min = 50, f0max = 500)
f0 <- median(pitch$F0s[pitch$VUVDecisions == 1])
gci <- cvp_gci_sedreams(speech, fs, f0mean = f0, polarity = 1)$gci
gci <- gci[gci > 0]
gci <- gci[approx(pitch$time, pitch$VUVDecisions, xout = gci,
                  method = "constant", rule = 2)$y == 1]
flow <- cvp_iaif_gci(speech, fs, gci)
```

## Glottal flow parameters

[`cvp_get_vq_params()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vq_params.md)
takes the glottal flow, its derivative and the closure instants. It
returns a matrix per measure, with the time in seconds in column 1 and
the value in column 2: normalised amplitude quotient (`NAQ`), quasi-open
quotient (`QOQ`), `H1H2`, harmonic richness factor (`HRF`) and parabolic
spectral parameter (`PSP`).

``` r

vq <- cvp_get_vq_params(flow$g, flow$gd, fs, gci)
sapply(vq, function(m) median(m[, 2][is.finite(m[, 2])]))
#>         NAQ         QOQ        H1H2         HRF         PSP 
#>  0.09537121  0.47916522  1.61962385 26.03611066  0.17438099
plot(vq$NAQ, xlab = "time (s)", ylab = "NAQ")
```

![](voice-quality_files/figure-html/vq-1.png)

## Residual-based measures

The maxima dispersion quotient
([`cvp_mdq()`](https://humlab-speech.github.io/covarepr/reference/cvp_mdq.md))
works on the linear prediction residual, and
[`cvp_peakslope()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakslope.md)
on the speech itself.

``` r

res <- cvp_lpcresidual(speech, 0.025 * fs, 0.005 * fs, fs / 1000 + 2)$res
mdq <- cvp_mdq(res, fs, gci)
ps <- cvp_peakslope(speech, fs)
c(MDQ = median(mdq[, 2], na.rm = TRUE), peakSlope = median(ps[, 2], na.rm = TRUE))
#>         MDQ   peakSlope 
#>  0.08347141 -0.36905072
```

Higher MDQ and a less negative peak slope go with breathier voice, lower
MDQ and a more negative slope with tenser voice.
