# covarepr: voice source analysis of speech

Pitch, voicing, glottal closure instants and glottal flow from speech
recordings, using the algorithms of the COVAREP voice analysis
repository.

## Details

A typical analysis of one recording runs in this order:

1.  [`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md)
    finds whether the recording is inverted.

2.  [`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md)
    estimates F0 and voicing.

3.  [`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md)
    locates the glottal closure instants.

4.  [`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md)
    or
    [`cvp_iaif_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_ola.md)
    estimates the glottal flow.

[`cvp_iaif()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif.md)
inverse filters a single frame, and
[`cvp_lpcresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_lpcresidual.md)
and
[`cvp_maxlpresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_maxlpresidual.md)
give linear prediction residuals.

Reference implementation: Degottex et al. (2014) .

Signals are numeric vectors holding one channel; `fs` is the sampling
rate in Hz. Rates of 8, 11.025, 16, 22.05, 32, 44.1, 48, 50 and 96 kHz
follow COVAREP most closely.

Option `covarepr.threads` (default 2) sets the number of OpenMP threads
for the wavelet filtering in
[`cvp_peakslope()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakslope.md)
and
[`cvp_mdq()`](https://humlab-speech.github.io/covarepr/reference/cvp_mdq.md)
and the iteration of
[`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md),
and the mel cepstra of
[`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md)
and HMPD. Results are the same for any number of threads; builds without
OpenMP use one.

## References

Degottex G, Kane J, Drugman T, Raitio T, Scherer S (2014). “COVAREP – a
collaborative voice analysis repository for speech technologies.” In
*Proceedings of the IEEE International Conference on Acoustics, Speech
and Signal Processing (ICASSP)*, 960–964.
[doi:10.1109/ICASSP.2014.6853739](https://doi.org/10.1109/ICASSP.2014.6853739)
.

## See also

Useful links:

- <https://humlab-speech.github.io/covarepr/>

- <https://github.com/humlab-speech/covarepr>

- Report bugs at <https://github.com/humlab-speech/covarepr/issues>

## Author

**Maintainer**: Fredrik Nylén <fredrik.nylen@umu.se>

Authors:

- Fredrik Nylén <fredrik.nylen@umu.se>

- Thomas Drugman (original COVAREP algorithms)

- Tuomo Raitio (original IAIF)

- John Kane (original COVAREP algorithms)

Other contributors:

- University of Mons \[copyright holder\]

- Aalto University \[copyright holder\]

- University of Crete \[copyright holder\]

- Foundation for Research and Technology-Hellas \[copyright holder\]

- Ircam-CNRS \[copyright holder\]

- Trinity College Dublin \[copyright holder\]

- Matteo Frigo (FFTW) \[copyright holder\]

- Steven G. Johnson (FFTW) \[copyright holder\]

- Massachusetts Institute of Technology (FFTW) \[copyright holder\]

- Sun Microsystems, Inc. (fdlibm 5.3, including s_erf.c from netlib)
  \[copyright holder\]
