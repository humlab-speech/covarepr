# Changelog

## covarepr 0.1.0

- First release: C++ port of the COVAREP voice analysis algorithms,
  verified against MATLAB output.
- Pipeline:
  [`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md),
  [`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md),
  [`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md),
  [`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md).
- Voice quality, voice activity, creaky voice, EGG, formant, envelope,
  sinusoidal and HMPD vocoder functions.
- Vignettes `covarepr` and `voice-quality`; bundled 2.5 s speech sample
  in `inst/extdata`.
- References are in `inst/REFERENCES.bib` and cited with Rdpack.
