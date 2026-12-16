# covarepr 0.1.0

* First release: C++ port of the COVAREP voice analysis algorithms, verified against MATLAB output.
* Pipeline: `cvp_polarity_reskew()`, `cvp_pitch_srh()`, `cvp_gci_sedreams()`, `cvp_iaif_gci()`.
* `cvp_mcep_te()`: COVAREP's mel cepstrum of the true envelope (the `COVAREP_feature_extraction` chain), also returning the envelopes.
* Voice quality, voice activity, creaky voice, EGG, formant, envelope, sinusoidal and HMPD vocoder functions.
* `cvp_peakslope()` and `cvp_mdq()`: faster wavelet filtering (zero taps skipped, outputs blocked in registers,
  OpenMP across outputs; option `covarepr.threads`, default 2). Output is bit-identical to the previous build for any thread count.
* Vignettes `covarepr` and `voice-quality`; bundled 2.5 s speech sample in `inst/extdata`.
* References are in `inst/REFERENCES.bib` and cited with Rdpack.
