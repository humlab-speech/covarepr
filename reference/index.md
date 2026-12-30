# Package index

## Core analysis pipeline

Polarity, pitch, closure instants, inverse filtering and residuals.

- [`covarepr`](https://humlab-speech.github.io/covarepr/reference/covarepr-package.md)
  [`covarepr-package`](https://humlab-speech.github.io/covarepr/reference/covarepr-package.md)
  : covarepr: voice source analysis of speech
- [`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md)
  : Glottal closure instants
- [`cvp_pitch_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_pitch_srh.md)
  : Pitch and voicing
- [`cvp_polarity_reskew()`](https://humlab-speech.github.io/covarepr/reference/cvp_polarity_reskew.md)
  : Speech polarity
- [`cvp_iaif()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif.md)
  : Glottal inverse filtering of one frame
- [`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md)
  : Glottal inverse filtering synchronised to closure instants
- [`cvp_iaif_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_ola.md)
  : Glottal inverse filtering in fixed frames
- [`cvp_lpcresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_lpcresidual.md)
  : Linear prediction residual
- [`cvp_maxlpresidual()`](https://humlab-speech.github.io/covarepr/reference/cvp_maxlpresidual.md)
  : Maximum-phase linear prediction residual

## Voice quality and creaky voice

- [`cvp_cpp()`](https://humlab-speech.github.io/covarepr/reference/cvp_cpp.md)
  : Cepstral peak prominence
- [`cvp_detect_creaky_voice()`](https://humlab-speech.github.io/covarepr/reference/cvp_detect_creaky_voice.md)
  : Creaky voice detection
- [`cvp_get_vq_params()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vq_params.md)
  : Voice quality parameters from the glottal flow
- [`cvp_mdq()`](https://humlab-speech.github.io/covarepr/reference/cvp_mdq.md)
  : Maxima dispersion quotient
- [`cvp_peakslope()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakslope.md)
  : Peak slope
- [`cvp_se_vq()`](https://humlab-speech.github.io/covarepr/reference/cvp_se_vq.md)
  : Glottal closure instants by SE-VQ

## Voice activity detection

- [`cvp_vad_drugman()`](https://humlab-speech.github.io/covarepr/reference/cvp_vad_drugman.md)
  : Voice activity detection by merging source and filter information
- [`cvp_vad_mfcc()`](https://humlab-speech.github.io/covarepr/reference/cvp_vad_mfcc.md)
  : Voice activity features: mel cepstra
- [`cvp_vad_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_vad_srh.md)
  : Voice activity features: summed residual harmonics

## Whole-signal features and formants

- [`cvp_covarep_feature_extraction()`](https://humlab-speech.github.io/covarepr/reference/cvp_covarep_feature_extraction.md)
  : COVAREP feature extraction for a signal
- [`cvp_covarep_feature_formant_extraction_perfile()`](https://humlab-speech.github.io/covarepr/reference/cvp_covarep_feature_formant_extraction_perfile.md)
  : COVAREP features and formants of a signal (per-file function)
- [`cvp_covarep_formant_extraction()`](https://humlab-speech.github.io/covarepr/reference/cvp_covarep_formant_extraction.md)
  : Formant tracks and vowel space of a signal
- [`cvp_complex_cepstrum()`](https://humlab-speech.github.io/covarepr/reference/cvp_complex_cepstrum.md)
  : Glottal source by complex cepstrum decomposition
- [`cvp_formant_cgdzp()`](https://humlab-speech.github.io/covarepr/reference/cvp_formant_cgdzp.md)
  : Formant tracking by chirp group delay
- [`cvp_get_vowel_space()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_vowel_space.md)
  : Vowel space area ratio
- [`cvp_maximum_voiced_frequency()`](https://humlab-speech.github.io/covarepr/reference/cvp_maximum_voiced_frequency.md)
  : Maximum voiced frequency
- [`cvp_modified_group_delay_feature()`](https://humlab-speech.github.io/covarepr/reference/cvp_modified_group_delay_feature.md)
  : Modified group delay features

## Electroglottograph (EGG)

- [`cvp_cro()`](https://humlab-speech.github.io/covarepr/reference/cvp_cro.md)
  : Closing peak edges of a differentiated EGG signal
- [`cvp_decom()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom.md)
  : Open quotient from an EGG signal by decomposition (DECOM)
- [`cvp_decom_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_decom_sig.md)
  : Open quotient of an EGG signal by DECOM, frame by frame
- [`cvp_oq_egg()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg.md)
  : Open quotient from an EGG signal by thresholding
- [`cvp_oq_egg_sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_oq_egg_sig.md)
  : Open quotient of an EGG signal by thresholding, frame by frame
- [`cvp_rim()`](https://humlab-speech.github.io/covarepr/reference/cvp_rim.md)
  : Rising and falling edges of the peaks above a threshold

## Glottal flow models

- [`cvp_Rd2tetpta()`](https://humlab-speech.github.io/covarepr/reference/cvp_Rd2tetpta.md)
  : Rd to the LF timing parameters
- [`cvp_gfm_spec_lf()`](https://humlab-speech.github.io/covarepr/reference/cvp_gfm_spec_lf.md)
  : Spectrum of the LF glottal flow derivative

## Spectral analysis and envelopes

- [`cvp_drugmanunwrapping()`](https://humlab-speech.github.io/covarepr/reference/cvp_drugmanunwrapping.md)
  : Phase unwrapping by the Schur-Cohn zero count

- [`cvp_fcht()`](https://humlab-speech.github.io/covarepr/reference/cvp_fcht.md)
  : Fan-chirp transform

- [`cvp_fchtgram()`](https://humlab-speech.github.io/covarepr/reference/cvp_fchtgram.md)
  : Short-time fan-chirp transform

- [`cvp_gba2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_gba2hspec.md)
  : Spectrum from ARMA coefficients

- [`cvp_env_dap()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dap.md)
  : Discrete all-pole (DAP) envelope

- [`cvp_env_dce_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_mfa.md)
  : Discrete cepstrum envelope from sinusoids of several frames

- [`cvp_env_dce_sfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dce_sfa.md)
  : Discrete cepstrum envelope from sinusoids (single frame)

- [`cvp_env_dli_mfa()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_dli_mfa.md)
  : Envelope from the derivative of the log amplitude (dLI-MFA)

- [`cvp_env_extrap_sins_dcny()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_extrap_sins_dcny.md)
  : Add DC and Nyquist components to sinusoidal parameters

- [`cvp_env_interp()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_interp.md)
  : Spectral envelope from sinusoidal parameters

- [`cvp_env_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_te.md)
  : True envelope of a spectrum

- [`cvp_env_xlp_avs()`](https://humlab-speech.github.io/covarepr/reference/cvp_env_xlp_avs.md)
  : Linear prediction weighted by the average magnitude of the signal
  (AVS-XLP)

- [`cvp_mcep_te()`](https://humlab-speech.github.io/covarepr/reference/cvp_mcep_te.md)
  :

  Mel cepstrum of the true envelope, as `COVAREP_feature_extraction`

- [`cvp_phase_rpspd()`](https://humlab-speech.github.io/covarepr/reference/cvp_phase_rpspd.md)
  : Relative phase shift (PD, RPS) of harmonics

- [`cvp_env_fihr()`](https://humlab-speech.github.io/covarepr/reference/env_fihr.md)
  [`cvp_env_fihrzp()`](https://humlab-speech.github.io/covarepr/reference/env_fihr.md)
  : Linear prediction with the harmonic structure flattened

- [`cvp_env_wlp_ste()`](https://humlab-speech.github.io/covarepr/reference/env_wlp_ste.md)
  [`cvp_env_swlp_ste()`](https://humlab-speech.github.io/covarepr/reference/env_wlp_ste.md)
  : Weighted linear prediction with short-time energy weighting

- [`cvp_circmap()`](https://humlab-speech.github.io/covarepr/reference/cvp_circmap.md)
  : Circular colour map

- [`cvp_delay2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_delay2spec.md)
  : Spectrum of a time delay

- [`cvp_fwcep2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_fwcep2hspec.md)
  : Half spectrum from a frequency-warped (mel) cepstrum

- [`cvp_hspec2fwcep()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2fwcep.md)
  : Frequency-warped (mel) cepstrum of half spectra

- [`cvp_hspec2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2spec.md)
  : Full spectra from half spectra

- [`cvp_spec2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec2hspec.md)
  : Half spectrum of a full spectrum

- [`cvp_spec_derivative()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_derivative.md)
  : Spectrum of the time derivative

- [`cvp_wrappednormestim()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormestim.md)
  : Wrapped normal parameters from angles

- [`cvp_wrappednormrnd()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormrnd.md)
  : Random wrapped normal angles

- [`cvp_wrappednormpdf()`](https://humlab-speech.github.io/covarepr/reference/wrappednorm.md)
  [`cvp_wrappednormcdf()`](https://humlab-speech.github.io/covarepr/reference/wrappednorm.md)
  : Wrapped normal distribution

- [`cvp_hspec2minphaseloghspec()`](https://humlab-speech.github.io/covarepr/reference/minphase.md)
  [`cvp_hspec2minphasehspec()`](https://humlab-speech.github.io/covarepr/reference/minphase.md)
  [`cvp_spec2minphasespec()`](https://humlab-speech.github.io/covarepr/reference/minphase.md)
  : Minimum-phase spectra by the real cepstrum

## Sinusoidal modelling

- [`cvp_ahm_air_analysis2()`](https://humlab-speech.github.io/covarepr/reference/cvp_ahm_air_analysis2.md)
  : Adaptive harmonic model analysis with iterative refinement of f0
  (aHM-AIR)
- [`cvp_get_optimal_winlen()`](https://humlab-speech.github.io/covarepr/reference/cvp_get_optimal_winlen.md)
  : Analysis window length around an f0 value
- [`cvp_hm_synthesis4()`](https://humlab-speech.github.io/covarepr/reference/cvp_hm_synthesis4.md)
  : Harmonic synthesis with interpolated amplitude and phase tracks
- [`cvp_rd_msp()`](https://humlab-speech.github.io/covarepr/reference/cvp_rd_msp.md)
  : Rd estimate from sinusoidal frames (MSP)
- [`cvp_sin2shm()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin2shm.md)
  : Harmonic model spectrum from sinusoidal parameters
- [`cvp_sin2sig()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin2sig.md)
  : Signal from sinusoidal parameters
- [`cvp_sin_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_analysis.md)
  : Sinusoidal analysis
- [`cvp_sin_synthesis_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_sin_synthesis_ola.md)
  : Overlap-add synthesis from sinusoidal frames
- [`cvp_spec_fit_freq_amp()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_fit_freq_amp.md)
  : Peak frequency and amplitude by parabolic interpolation of the log
  spectrum
- [`cvp_spec_getsins()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins.md)
  : Sinusoidal parameters from the peaks of a spectrum
- [`cvp_spec_getsins_f0()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_getsins_f0.md)
  : Sinusoidal parameters of a harmonic spectrum with a known f0

## HMPD vocoder

- [`cvp_hmpd_amplitude_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_decompress.md)
  : Decompress the HMPD amplitude to harmonic log amplitudes and phases
- [`cvp_hmpd_amplitude_envelope_estimate()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_envelope_estimate.md)
  : HMPD amplitude envelope estimation
- [`cvp_hmpd_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_analysis.md)
  : HMPD vocoder analysis
- [`cvp_hmpd_features_compress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_features_compress.md)
  : Compress HMPD features
- [`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md)
  : Default options of the HMPD vocoder
- [`cvp_hmpd_phase_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_decompress.md)
  : Decompress the HMPD phase to relative phase shifts
- [`cvp_hmpd_phase_pdd_correction()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_pdd_correction.md)
  : Cap the phase deviation of outliers
- [`cvp_hmpd_synthesis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_synthesis.md)
  : HMPD vocoder synthesis
- [`cvp_hmpd_phase_smooth()`](https://humlab-speech.github.io/covarepr/reference/hmpd_phase_stats.md)
  [`cvp_hmpd_phase_mean()`](https://humlab-speech.github.io/covarepr/reference/hmpd_phase_stats.md)
  [`cvp_hmpd_phase_deviation()`](https://humlab-speech.github.io/covarepr/reference/hmpd_phase_stats.md)
  : Smoothed, mean and deviation of the phase distortion

## Interpolation helpers
