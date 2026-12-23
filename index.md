# covarepr

[![R-CMD-check](https://github.com/humlab-speech/covarepr/actions/workflows/r.yml/badge.svg)](https://github.com/humlab-speech/covarepr/actions/workflows/r.yml)

Voice source analysis of speech in R: speech polarity, pitch and
voicing, glottal closure instants, linear prediction residuals and
glottal flow. The algorithms are those of
[COVAREP](https://github.com/covarep/covarep) and give matching results
without MATLAB.

## Install

You need R 4.1 or later and a C++ compiler (Rtools on Windows, the Xcode
command line tools on macOS). From the directory that holds the package:

``` r

install.packages(c("Rcpp", "RcppArmadillo", "jsonlite", "av"))   # av: to read audio files
install.packages("covarepr", repos = NULL, type = "source")
```

## Analyse a recording

Signals are numeric vectors with one channel, scaled to the range -1
to 1. This example reads a file with the `av` package.

``` r

library(covarepr)

audio <- av::read_audio_bin("recording.wav", channels = 1)
fs <- attr(audio, "sample_rate")
speech <- as.numeric(audio) / 2^31

# 1. Correct the polarity
speech <- cvp_polarity_reskew(speech, fs) * speech

# 2. Pitch and voicing, every 10 ms
pitch <- cvp_pitch_srh(speech, fs, f0min = 50, f0max = 500)
f0 <- median(pitch$F0s[pitch$VUVDecisions == 1])

# 3. Glottal closure instants in voiced speech
gci <- cvp_gci_sedreams(speech, fs, f0mean = f0, polarity = 1)$gci
gci <- gci[gci > 0]
voiced <- approx(pitch$time, pitch$VUVDecisions, xout = gci, method = "constant", rule = 2)$y
gci <- gci[voiced == 1]

# 4. Glottal flow
flow <- cvp_iaif_gci(speech, fs, gci)

plot(pitch$time, ifelse(pitch$VUVDecisions == 1, pitch$F0s, NA), xlab = "time (s)", ylab = "F0 (Hz)")
plot(seq_along(speech) / fs, flow$g, type = "l", xlab = "time (s)", ylab = "glottal flow")
```

Recordings without voiced speech give no pitch to work from, and step 3
stops with an error.

## Functions

| Function | Gives |
|----|----|
| [`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md) | whether the recording is inverted |
| [`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md) | F0, voicing decision and its strength, per frame |
| [`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md) | glottal closure instants |
| [`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md) | glottal flow, synchronised to the closure instants |
| [`cvp_iaif_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_ola.md) | glottal flow, in fixed frames |
| [`cvp_iaif()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif.md) | glottal flow and vocal tract filter of a single frame |
| [`cvp_lpcresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_lpcresidual.md) | linear prediction residual |
| [`cvp_maxlpresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_maxlpresidual.md) | sparser, maximum-phase aware residual |

Each has a help page with its arguments, results, an example and the
publication describing the method; start at
[`?covarepr`](https://humlab-speech.github.io/covarepr/reference/covarepr-package.md).

## Sampling rates

Prefer 8, 11.025, 16, 22.05, 32, 44.1, 48, 50 or 96 kHz. At other rates
the polarity and closure instant functions warn that their results have
not been compared with COVAREP’s.

## Citing and licence

Please cite COVAREP (see
[`?covarepr`](https://humlab-speech.github.io/covarepr/reference/covarepr-package.md))
and the publication given on the help page of each method you use.
Licence: GPL (\>= 3); the original authors are listed in
`inst/COPYRIGHTS`.
