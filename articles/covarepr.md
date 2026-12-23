# Getting started: from a recording to the glottal flow

covarepr analyses the voice source of speech: pitch, voicing, glottal
closure instants (GCIs) and the glottal flow. A typical analysis follows
four steps. Signals are numeric vectors with one channel, scaled to -1
to 1, and `fs` is the sampling rate in Hz.

## A recording

The package ships 2.5 s of read speech (CMU ARCTIC, 16 kHz).

``` r

smp <- readRDS(system.file("extdata", "speech_sample.rds", package = "covarepr"))
speech <- smp$wave
fs <- smp$fs
plot(seq_along(speech) / fs, speech, type = "l", xlab = "time (s)", ylab = "amplitude")
```

![](covarepr_files/figure-html/load-1.png)

With your own file, `av::read_audio_bin("file.wav", channels = 1)` gives
the samples (divide by `2^31` for the range -1 to 1) and the rate in its
`sample_rate` attribute.

## 1. Correct the polarity

[`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md)
returns `1` for a correct recording and `-1` for an inverted one.
Multiply the signal by the result.

``` r

polarity <- cvp_polarity_reskew(speech, fs)
polarity
#> [1] 1
speech <- polarity * speech
```

## 2. Pitch and voicing

[`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md)
gives F0, a voicing decision (`VUVDecisions`, 1 = voiced) and its
strength every 10 ms.

``` r

pitch <- cvp_pitch_srh(speech, fs, f0min = 50, f0max = 500)
f0 <- median(pitch$F0s[pitch$VUVDecisions == 1])
f0
#> [1] 135
plot(pitch$time, ifelse(pitch$VUVDecisions == 1, pitch$F0s, NA),
     xlab = "time (s)", ylab = "F0 (Hz)")
```

![](covarepr_files/figure-html/pitch-1.png)

## 3. Glottal closure instants

[`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md)
returns closure instants in seconds, also in unvoiced stretches. Keep
the positive values that fall in voiced frames.

``` r

gci <- cvp_gci_sedreams(speech, fs, f0mean = f0, polarity = 1)$gci
gci <- gci[gci > 0]
voiced <- approx(pitch$time, pitch$VUVDecisions, xout = gci,
                 method = "constant", rule = 2)$y
gci <- gci[voiced == 1]
length(gci)
#> [1] 218
```

## 4. Glottal flow

[`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md)
inverse filters the speech in segments synchronised to the closure
instants. `g` is the glottal flow and `gd` its derivative.

``` r

flow <- cvp_iaif_gci(speech, fs, gci)
t <- seq_along(speech) / fs
win <- t > 0.9 & t < 1.0
plot(t[win], speech[win], type = "l", xlab = "time (s)", ylab = "speech")
abline(v = gci[gci > 0.9 & gci < 1.0], col = "red", lty = 3)
```

![](covarepr_files/figure-html/iaif-1.png)

``` r

plot(t[win], flow$g[win], type = "l", xlab = "time (s)", ylab = "glottal flow")
```

![](covarepr_files/figure-html/iaif-2.png)

## Next steps

- Voice quality measures from the flow:
  [`vignette("voice-quality")`](https://humlab-speech.github.io/covarepr/articles/voice-quality.md).
- Sampling rates of 8, 11.025, 16, 22.05, 32, 44.1, 48, 50 and 96 kHz
  match COVAREP most closely; other rates give a warning.
- Every function has a help page with its arguments, results and the
  publication behind the method; start at
  [`?covarepr`](https://humlab-speech.github.io/covarepr/reference/covarepr-package.md).
