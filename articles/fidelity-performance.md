# Fidelity and speed compared with COVAREP in MATLAB

covarepr is a C++ port of the MATLAB code in
[COVAREP](https://github.com/covarep/covarep). This article puts numbers
on two questions: how closely do the results match MATLAB’s, and how
fast is the port? It is built from snapshots of test and benchmark
output, so it needs neither MATLAB nor the test fixtures. The commands
that regenerate the snapshots are at the end.

The reference is COVAREP commit `5a2be5d`, run in MATLAB R2025b on an
Apple M1 Pro (arm64, macOS, 10 threads). covarepr, built with `-O2`, was
timed on the same machine under R 4.6.1.

## Summary

- **Fidelity.** 5,188 output arrays (5.1 million values) were compared
  with MATLAB’s. 47% are bit-for-bit identical and 87% agree to 1e-12 of
  the reference peak. 98% agree to 1e-9 and the worst comparison is
  7.6e-04. The larger errors sit in ill-conditioned computations that
  MATLAB itself cannot repeat to the last digit.
- **Sampling rate.** Polarity, F0 and voicing are identical at every
  rate from 8 to 96 kHz. Up to 22.05 kHz, 71 of 72 combinations of
  function, signal and rate agree to 1e-6 or better; the exception is
  `iaif_gci` on the vowel at 16 kHz (3.4e-03). Above that, the outputs
  built on linear prediction (residual, glottal flow, closure instants)
  diverge on a synthetic vowel; see below.
- **Speed.** Of 26 pairs of pipeline stage and recording, covarepr is
  faster than MATLAB in 18, up to 18 times, and slower in 8
  (`gci_sedreams`, `iaif_gci`, `mdq`, `peakslope`,
  `hmpd_analysis_features`), by up to 2 times. The advantage over MATLAB
  shrinks as the sampling rate grows.

## What is compared

MATLAB’s outputs were recorded as float64 arrays (`tools/matlab/fx_*.m`,
2,430 cases in the repository) for speech, sustained vowels, EGG
recordings and synthetic signals: pulse trains, vowels, noise, silence,
DC offset, clipping and very short inputs. The test suite runs covarepr
on the same inputs and compares each output array.

COVAREP holds 436 `.m` files. 140 are library code the package needs,
and all are ported. The other 296 are third-party `voicebox` files that
COVAREP does not call (232), scripts and templates that are not library
code (40), the filter-bank code (19) and a few GUI or progress-bar
helpers.

**Error measure.** For an output array, the error is
`max |covarepr - MATLAB| / max |MATLAB|`: the largest difference as a
fraction of the reference peak. Phases compared modulo 2π and outputs
whose reference is all zero use the absolute error instead. An output is
*identical* when every value, including the positions of `NaN` and
`Inf`, equals MATLAB’s.

**Random numbers.** MATLAB’s and R’s generators differ. Functions that
draw random numbers (random phases in the HMPD vocoder, for example) are
tested by replaying MATLAB’s recorded draws and checking that covarepr
consumes the same number.

**Tolerances.** The tests demand exact equality for decisions (polarity,
F0, voicing, closure instants) and a relative tolerance of 1e-10
elsewhere. A few outputs have a larger documented bound; these are
listed in `tests/testthat/helper-bounds.R` and explained in
[QUIRKS.md](https://github.com/humlab-speech/covarepr/blob/main/QUIRKS.md).

## Fidelity on the committed fixtures

Each bar below is one family of functions; the segments show how its
comparisons are distributed over error classes. The classes are
cumulative bands of the error measure.

![Stacked horizontal bars, one per function family, showing the share of
comparisons that are identical or within 1e-12, 1e-9 and 1e-6 of the
reference peak. Most of every bar is identical or within
1e-12.](fidelity-performance_files/figure-html/class-bars-1.png)

*Number of comparisons in brackets. Classes are cumulative: “\<= 1e-9”
holds errors above 1e-12 and up to 1e-9.*

| Family | Units | Comparisons | Values (thousands) | Identical | Within 1e-9 | Worst error |
|:---|---:|---:|---:|---:|---:|---:|
| Voice quality and creak | 9 | 1,279 | 581 | 71% | 100% | 1.1e-04 |
| Pipeline | 8 | 1,236 | 2,905 | 41% | 96% | 7.6e-04 |
| MATLAB built-ins | 16 | 701 | 741 | 55% | 100% | 1.0e-09 |
| Spectra and envelopes | 30 | 580 | 113 | 27% | 100% | 2.1e-11 |
| Features and formants | 8 | 424 | 277 | 27% | 98% | 1.0e-04 |
| Voice activity | 5 | 406 | 49 | 17% | 97% | 3.6e-07 |
| EGG | 7 | 288 | 38 | 86% | 100% | 3.2e-15 |
| Sinusoidal and glottal models | 12 | 190 | 174 | 32% | 99% | 1.4e-09 |
| HMPD vocoder | 10 | 84 | 261 | 23% | 96% | 2.2e-08 |

Identical output is rare in these figures for code that goes through an
FFT or a linear solver. They were recorded before covarepr took over
MATLAB’s own FFT (FFTW 3.3.8) and elementary functions (fdlibm 5.3),
when covarepr used a different FFT library and Armadillo, so last-bit
rounding differed even when the algorithm was the same. The usual
signature of that is an error near 1e-16. On macOS arm64 FFTs,
elementary functions, `sum`, `filter` and `resample` now match MATLAB
bit for bit, and only the remaining sites listed in QUIRKS.md
(“Numerics”) still differ. EGG analysis, which uses neither, is
identical or within 1e-12 on 100% of its comparisons.

### Largest deviations

| Function | Comparisons | Worst error | Cause |
|:---|---:|---:|:---|
| iaif_gci | 76 | 7.6e-04 | constant input (`syn_dc`): 1-ulp noise moves the port’s own output as much; bound set per case |
| detect_creaky_voice | 30 | 1.1e-04 | creak probability, a network output downstream of the ill-conditioned Ishi band-pass |
| COVAREP_feature_extraction | 73 | 1.0e-04 | Rd: the Brent search (`TolX = 0.01`) follows rounding in its objective |
| COVAREP_feature_formant_extraction_perfile | 159 | 1.0e-04 | same Rd search |
| gci_sedreams | 117 | 6.4e-06 | mean-based signal passes an ill-conditioned high-pass that amplifies last-bit differences |
| get_kd_creak_features | 80 | 1.5e-06 | residual peak prominence follows the LP residual, whose parity gap is 1e-8 |
| VAD_Drugman | 60 | 3.6e-07 | posteriors of the networks inherit the LPC and SRH rounding gap (about 1e-8) |
| complex_cepstrum | 5 | 4.9e-08 | log spectrum, unwrapped phase and exp amplify FFT rounding |
| VAD_Drugman_FeatureExtraction | 252 | 2.9e-08 | LPC error and SRH rows inherit the LPC rounding gap (about 1e-8) |
| phase statistics | 14 | 2.2e-08 | branch at \|z\| = 1: within one ulp MATLAB returns 0, the port up to 1.5e-8 |
| lpcresidual | 38 | 1.9e-08 | autocorrelation by FFT differs in the last bit; LPC amplifies it |
| iaif | 545 | 2.5e-09 | inherits the LPC rounding noise |

All of these pass their documented bounds. The causes recorded for them
are rounding, amplified by ill-conditioned steps, and not differences in
the algorithm.

Every function, with its comparisons and worst error

| Family | Function | Comparisons | Values | Identical | Worst error |
|:---|:---|---:|---:|---:|---:|
| Voice quality and creak | detect_creaky_voice | 30 | 2,044 | 67% | 1.1e-04 |
| Voice quality and creak | get_kd_creak_features | 80 | 7,800 | 26% | 1.5e-06 |
| Voice quality and creak | cpp | 120 | 15,700 | 63% | 9.4e-10 |
| Voice quality and creak | get_vq_params | 670 | 134,041 | 73% | 4.0e-11 |
| Voice quality and creak | get_ishi_params_inter | 56 | 395,820 | 48% | 1.6e-15 |
| Voice quality and creak | ishi_creak_detection | 101 | 4,932 | 70% | 1.6e-15 |
| Voice quality and creak | peakslope | 30 | 2,080 | 63% | 7.5e-16 |
| Voice quality and creak | mdq | 136 | 11,680 | 100% | 0 |
| Voice quality and creak | se_vq | 56 | 6,786 | 100% | 0 |
| Pipeline | iaif_gci | 76 | 856,224 | 11% | 7.6e-04 |
| Pipeline | gci_sedreams | 117 | 347,827 | 76% | 6.4e-06 |
| Pipeline | lpcresidual | 38 | 229,347 | 16% | 1.9e-08 |
| Pipeline | iaif | 545 | 152,022 | 25% | 2.5e-09 |
| Pipeline | pitch, GCI and flow chain | 105 | 274,851 | 67% | 1.3e-09 |
| Pipeline | pitch_srh | 200 | 16,620 | 82% | 1.0e-09 |
| Pipeline | iaif_ola | 136 | 842,752 | 18% | 9.3e-10 |
| Pipeline | maxlpresidual | 19 | 185,535 | 16% | 4.1e-10 |
| MATLAB built-ins | linear prediction | 23 | 250 | 57% | 1.0e-09 |
| MATLAB built-ins | orders, cut-offs and denominators | 172 | 1,072 | 22% | 6.9e-11 |
| MATLAB built-ins | output of the designed filters | 4 | 16,000 | 0% | 2.9e-12 |
| MATLAB built-ins | statistics and scalar helpers | 40 | 10,959 | 60% | 7.2e-13 |
| MATLAB built-ins | FIR least squares, Kaiser window and resample | 45 | 428,649 | 9% | 1.8e-13 |
| MATLAB built-ins | roots, fminbnd and k-means | 35 | 109 | 86% | 4.8e-14 |
| MATLAB built-ins | filtering and smoothing | 59 | 71,678 | 69% | 3.8e-14 |
| MATLAB built-ins | windows, framing and DCT | 35 | 18,752 | 71% | 1.3e-15 |
| MATLAB built-ins | network forward pass matches sim() | 4 | 400 | 0% | 1.0e-15 |
| MATLAB built-ins | FFT and correlation | 26 | 72,169 | 15% | 6.0e-16 |
| MATLAB built-ins | interpolation | 73 | 13,031 | 55% | 5.8e-16 |
| MATLAB built-ins | spectrogram | 18 | 93,726 | 61% | 3.2e-16 |
| MATLAB built-ins | conv, unique, nextpow2, toeplitz, poly, corrcoef | 20 | 113 | 90% | 2.4e-16 |
| MATLAB built-ins | peak finders | 129 | 13,684 | 94% | 2.0e-16 |
| MATLAB built-ins | band-pass numerators have MATLAB’s shape, and its gain where conditioning allows | 8 | 120 | 88% | 2.5e-17 |
| MATLAB built-ins | fzero | 10 | 10 | 100% | 0 |
| Spectra and envelopes | weighted linear prediction | 28 | 5,246 | 14% | 2.1e-11 |
| Spectra and envelopes | env_fihr and env_fihrzp | 28 | 268 | 0% | 2.0e-11 |
| Spectra and envelopes | env_xlp_avs | 12 | 27,552 | 50% | 1.0e-12 |
| Spectra and envelopes | discrete cepstrum envelopes | 66 | 5,710 | 0% | 2.2e-13 |
| Spectra and envelopes | fcht and fchtgram | 24 | 10,150 | 42% | 2.5e-14 |
| Spectra and envelopes | env_dap | 15 | 1,495 | 0% | 2.3e-14 |
| Spectra and envelopes | phase_rpspd | 19 | 22,284 | 0% | 9.0e-15 |
| Spectra and envelopes | env_te | 24 | 8,113 | 42% | 3.1e-15 |
| Spectra and envelopes | drugmanunwrapping | 18 | 2,332 | 28% | 2.5e-15 |
| Spectra and envelopes | env_dli_mfa | 8 | 2,056 | 0% | 1.9e-15 |
| Spectra and envelopes | gba2hspec | 13 | 659 | 23% | 1.3e-15 |
| Spectra and envelopes | wrappednormrnd | 2 | 40 | 0% | 7.7e-16 |
| Spectra and envelopes | minimum-phase spectra | 18 | 452 | 0% | 6.9e-16 |
| Spectra and envelopes | harmscale2hertzscale | 14 | 916 | 57% | 6.5e-16 |
| Spectra and envelopes | wrappednormestim | 4 | 12 | 0% | 4.6e-16 |
| Spectra and envelopes | circmap | 1 | 192 | 0% | 4.4e-16 |
| Spectra and envelopes | env_interp | 160 | 20,560 | 5% | 4.4e-16 |
| Spectra and envelopes | irregsampling2uniformsampling | 4 | 104 | 25% | 3.8e-16 |
| Spectra and envelopes | gen_analysis_times | 9 | 1,047 | 89% | 1.2e-16 |
| Spectra and envelopes | env_extrap_sins_dcny | 24 | 2,848 | 75% | 1.1e-16 |
| Spectra and envelopes | wrapped normal pdf and cdf | 14 | 170 | 64% | 1.1e-16 |
| Spectra and envelopes | delay2spec | 35 | 280 | 80% | 1.1e-16 |
| Spectra and envelopes | interp1td | 9 | 56 | 89% | 2.6e-17 |
| Spectra and envelopes | bandwidth2rootradius | 1 | 4 | 100% | 0 |
| Spectra and envelopes | interp1_fixnan | 13 | 74 | 100% | 0 |
| Spectra and envelopes | interp1ordered | 3 | 17 | 100% | 0 |
| Spectra and envelopes | polystab2 | 4 | 15 | 100% | 0 |
| Spectra and envelopes | replacezeros | 2 | 13 | 100% | 0 |
| Spectra and envelopes | spec_derivative | 6 | 561 | 100% | 0 |
| Spectra and envelopes | spec2hspec | 2 | 15 | 100% | 0 |
| Features and formants | COVAREP_feature_extraction | 73 | 8,526 | 10% | 1.0e-04 |
| Features and formants | COVAREP_feature_formant_extraction_perfile | 159 | 18,444 | 19% | 1.0e-04 |
| Features and formants | complex_cepstrum | 5 | 105,935 | 20% | 4.9e-08 |
| Features and formants | modified_group_delay_feature | 78 | 135,096 | 38% | 7.2e-15 |
| Features and formants | getVowelSpace | 19 | 226 | 11% | 2.9e-15 |
| Features and formants | maximum_voiced_frequency | 60 | 4,835 | 23% | 5.8e-16 |
| Features and formants | COVAREP_formant_extraction | 4 | 902 | 50% | 1.9e-16 |
| Features and formants | formant_CGDZP | 26 | 3,148 | 100% | 0 |
| Voice activity | VAD_Drugman | 60 | 5,210 | 28% | 3.6e-07 |
| Voice activity | VAD_Drugman_FeatureExtraction | 252 | 21,882 | 13% | 2.9e-08 |
| Voice activity | VAD_MFCC | 13 | 13,572 | 8% | 2.1e-13 |
| Voice activity | spectrum helpers | 21 | 3,687 | 14% | 4.0e-15 |
| Voice activity | VAD_SRH | 60 | 4,468 | 27% | 3.6e-15 |
| EGG | peakdet | 50 | 37,346 | 50% | 3.2e-15 |
| EGG | oq_egg | 108 | 108 | 89% | 1.3e-15 |
| EGG | peakdet helpers | 4 | 46 | 50% | 2.3e-16 |
| EGG | decom | 108 | 108 | 99% | 2.0e-16 |
| EGG | frame-wise EGG functions | 12 | 684 | 92% | 1.9e-16 |
| EGG | PicDetect and NombredePics | 2 | 24 | 100% | 0 |
| EGG | trimmer | 4 | 22 | 100% | 0 |
| Sinusoidal and glottal models | ahm_air_analysis2 | 35 | 35,207 | 17% | 1.4e-09 |
| Sinusoidal and glottal models | sin_analysis | 61 | 96,589 | 39% | 5.7e-10 |
| Sinusoidal and glottal models | sin_synthesis_ola | 4 | 16,000 | 0% | 4.1e-12 |
| Sinusoidal and glottal models | hm_synthesis4 | 5 | 18,500 | 0% | 3.3e-14 |
| Sinusoidal and glottal models | rd_msp | 4 | 30 | 0% | 3.0e-14 |
| Sinusoidal and glottal models | spectral peak helpers | 45 | 5,989 | 33% | 2.6e-15 |
| Sinusoidal and glottal models | sin2sig | 6 | 660 | 50% | 2.1e-15 |
| Sinusoidal and glottal models | mainlobebw | 6 | 6 | 33% | 2.0e-15 |
| Sinusoidal and glottal models | gfm_spec_lf | 9 | 467 | 0% | 2.6e-16 |
| Sinusoidal and glottal models | sin2shm | 6 | 324 | 33% | 5.6e-17 |
| Sinusoidal and glottal models | interp1_extrapbounds | 6 | 22 | 100% | 0 |
| Sinusoidal and glottal models | Rd2tetpta | 3 | 21 | 100% | 0 |
| HMPD vocoder | phase statistics | 14 | 5,772 | 14% | 2.2e-08 |
| HMPD vocoder | hmpd_analysis | 24 | 83,614 | 0% | 3.1e-10 |
| HMPD vocoder | hmpd_synthesis | 2 | 8,000 | 0% | 7.3e-14 |
| HMPD vocoder | hmpd_phase_decompress | 2 | 3,108 | 0% | 7.9e-15 |
| HMPD vocoder | hmpd_amplitude_envelope_estimate | 12 | 64,238 | 33% | 6.2e-15 |
| HMPD vocoder | hmpd_features_compress | 15 | 86,238 | 60% | 4.5e-15 |
| HMPD vocoder | hmpd_amplitude_decompress | 6 | 9,324 | 33% | 1.1e-15 |
| HMPD vocoder | fillf0 | 3 | 360 | 67% | 6.1e-16 |
| HMPD vocoder | hlin2hlog | 3 | 500 | 0% | 2.4e-16 |
| HMPD vocoder | philin2philog | 3 | 85 | 0% | 1.5e-16 |

## Fidelity across sampling rates

The committed fixtures cover the common rates 8 and 11.025 kHz in full.
A separate sweep runs the pipeline on 0.1 s of speech (`arctic_a0007`)
and on a synthetic vowel at all eight rates the filter tables cover,
from 8 to 96 kHz. The plot shows the largest error over all outputs of
each function. The linear prediction order follows the rate
(`fs / 1000 + 2`), so at 96 kHz the vowel frame has order 98.

![Nine small panels, one per function, plotting the largest error
against sampling rate for speech and for a synthetic vowel. Polarity is
identical and pitch stays below 1e-9 at all rates. The linear prediction
outputs rise with the sampling rate and, on the vowel, several exceed
1e-3 at 48 and 96
kHz.](fidelity-performance_files/figure-html/rate-plot-1.png)

*Blue circles: speech. Red triangles: synthetic vowel. The dotted line
at 1 marks an error as large as the signal.*

The residual, closure instants and glottal flow are the sensitive
outputs. They start from an autocorrelation computed by FFT, which
MATLAB’s FFTW and covarepr’s earlier FFT library rounded differently in
the last bit (on macOS arm64 the autocorrelation is now identical; on
Linux and Windows it still differs in the last bit). At the high LPC
orders of 32 to 96 kHz that difference moves the coefficients by an
amount comparable to the coefficients themselves
([QUIRKS.md](https://github.com/humlab-speech/covarepr/blob/main/QUIRKS.md)),
so the residual and the flow that follow can differ by as much as the
signal. The synthetic vowel, with three sharp resonances, is hit much
harder than speech, and the trend is not monotone (the vowel at 44.1 kHz
is close again). Treat these two excerpts as an indication, not as a
population estimate.

The decisions that later stages depend on (polarity, F0, voicing and
closure instants) are identical in 159 of 160 comparisons. The
exceptions are at 96 kHz.

Decision outputs by rate, and the worst error per function, rate and
signal

| Rate (kHz) | Decision outputs | Identical |
|-----------:|-----------------:|----------:|
|      8.000 |               20 |        20 |
|     11.025 |               20 |        20 |
|     16.000 |               20 |        20 |
|     22.050 |               20 |        20 |
|     32.000 |               20 |        20 |
|     44.100 |               20 |        20 |
|     48.000 |               20 |        20 |
|     96.000 |               20 |        19 |

| Function | Signal | 8 kHz | 11.025 kHz | 16 kHz | 22.05 kHz | 32 kHz | 44.1 kHz | 48 kHz | 96 kHz |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| chain | speech | 1.8e-13 | 3.9e-13 | 2.4e-12 | 2.4e-09 | 8.5e-08 | 6.5e-07 | 2.9e-06 | 2.6e-05 |
| gci_sedreams | speech | 2.6e-09 | 5.5e-09 | 6.3e-08 | 1.7e-07 | 1.2e-06 | 3.2e-06 | 9.1e-06 | 2.0e-04 |
| iaif | speech | 2.2e-12 | 1.2e-12 | 6.8e-13 | 1.4e-11 | 5.0e-09 | 2.4e-09 | 4.6e-09 | 2.7e-08 |
| iaif_gci | speech | 5.1e-13 | 1.7e-12 | 7.9e-12 | 1.5e-10 | 2.1e-07 | 4.2e-08 | 3.4e-07 | 3.1e-07 |
| iaif_ola | speech | 1.3e-12 | 3.7e-12 | 1.1e-11 | 5.8e-11 | 4.2e-07 | 3.7e-08 | 2.3e-07 | 6.0e-07 |
| lpcresidual | speech | 7.8e-14 | 6.3e-14 | 1.3e-12 | 2.1e-08 | 1.8e-07 | 1.3e-06 | 7.2e-06 | 3.9e-05 |
| maxlpresidual | speech | 9.7e-16 | 4.3e-14 | 1.3e-14 | 6.5e-12 | 3.1e-09 | 2.3e-09 | 3.0e-08 | 9.1e-07 |
| pitch_srh | speech | 4.7e-15 | 2.8e-15 | 3.9e-15 | 5.7e-15 | 1.4e-15 | 3.1e-15 | 6.3e-15 | 1.7e-14 |
| polarity_reskew | speech | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| chain | vowel | 1.8e-12 | 1.5e-10 | 1.1e-09 | 2.7e-08 | 1.3e-04 | 1.4e-06 | 4.0e-02 | 6.1e-01 |
| gci_sedreams | vowel | 2.0e-09 | 3.9e-09 | 7.3e-08 | 9.7e-08 | 8.7e-05 | 1.4e-06 | 2.5e-02 | 4.1e-01 |
| iaif | vowel | 2.6e-13 | 5.6e-11 | 9.0e-11 | 6.4e-10 | 1.3e-05 | 1.9e-08 | 1.6e-03 | 1.4e-02 |
| iaif_gci | vowel | 2.4e-12 | 2.5e-10 | 3.4e-03 | 4.5e-09 | 5.8e-03 | 5.5e-07 | 1.0e+00 | 6.2e+00 |
| iaif_ola | vowel | 4.1e-12 | 1.2e-10 | 2.2e-10 | 5.7e-09 | 1.8e-05 | 2.8e-08 | 1.1e-02 | 4.8e-02 |
| lpcresidual | vowel | 7.8e-12 | 9.3e-10 | 4.9e-09 | 6.9e-08 | 3.6e-04 | 4.0e-06 | 1.3e-01 | 1.8e+00 |
| maxlpresidual | vowel | 2.5e-13 | 2.6e-11 | 1.8e-10 | 1.1e-09 | 9.4e-06 | 6.3e-08 | 5.9e-04 | 4.5e-03 |
| pitch_srh | vowel | 4.2e-15 | 1.3e-11 | 1.1e-10 | 6.4e-11 | 2.9e-11 | 4.9e-10 | 1.6e-10 | 4.3e-10 |
| polarity_reskew | vowel | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

## Speed

Both sides time the same stages with the same arguments: the median of
five calls after one warm-up. MATLAB uses `tic`/`toc`
(`tools/matlab/bench_baseline.m`) and covarepr `bench::mark()` on an
installed `-O2` build (`tools/bench/bench_stages.R`). The two recordings
are a 4 s sustained vowel at 44.1 kHz (`a1`) and 3 s of read speech at
16 kHz (`arctic_a0007`).

The comparison is not strictly like for like. covarepr uses two OpenMP
threads by default (option `covarepr.threads`) in the wavelet filtering
of `mdq` and `peakslope`, across spectra in `env_te`, and in the mel
cepstra of HMPD; everything else, the FFT included, is single-threaded.
MATLAB may use up to ten threads. The covarepr timings include the
R-level argument checks and conversion.

![Dot plot of the speed ratio of covarepr over MATLAB for thirteen
analysis stages on two recordings, on a logarithmic axis with a vertical
line at 1. Most stages are 1 to 3 times faster, detect_creaky_voice on
the vowel is 17 times faster, and mdq, peakslope and
hmpd_analysis_features are slightly
slower.](fidelity-performance_files/figure-html/speed-plot-1.png)

| Stage | MATLAB (s) | covarepr (s) | Ratio | MATLAB (s) | covarepr (s) | Ratio |
|:---|---:|---:|---:|---:|---:|---:|
| detect_creaky_voice | 9.1 | 0.5 | 18 | 0.25 | 0.16 | 1.6 |
| VAD_Drugman | 0.22 | 0.071 | 3 | 0.15 | 0.05 | 2.9 |
| env_te | 0.34 | 0.2 | 1.7 | 0.29 | 0.14 | 2.1 |
| get_vq_params | 0.57 | 0.39 | 1.5 | 0.21 | 0.12 | 1.8 |
| rd_msp | 0.14 | 0.089 | 1.6 | 0.092 | 0.062 | 1.5 |
| pitch_srh | 0.1 | 0.077 | 1.3 | 0.071 | 0.052 | 1.4 |
| sin_analysis | 0.21 | 0.17 | 1.2 | 0.12 | 0.095 | 1.3 |
| formant_CGDZP | 0.051 | 0.049 | 1 | 0.021 | 0.019 | 1.1 |
| gci_sedreams | 0.11 | 0.13 | 0.82 | 0.032 | 0.023 | 1.4 |
| hmpd_analysis_features | 0.17 | 0.19 | 0.92 | 0.12 | 0.13 | 0.93 |
| iaif_gci | 0.15 | 0.24 | 0.63 | 0.049 | 0.043 | 1.1 |
| peakslope | 0.042 | 0.058 | 0.73 | 0.013 | 0.017 | 0.8 |
| mdq | 0.027 | 0.05 | 0.54 | 0.01 | 0.015 | 0.7 |

*Left block: sustained vowel `a1`. Right block: read speech
`arctic_a0007`. Ratio is MATLAB time over covarepr time.*

`mdq` and `peakslope` remain slower than MATLAB, by up to two times on
`a1`. Both run a multi-scale filter bank over the whole signal, which
MATLAB computes with `conv`; covarepr keeps MATLAB’s order of additions
so that the output is unchanged, which rules out FFT convolution.
`hmpd_analysis_features` is about as fast as MATLAB. `env_te` and
`sin_analysis` are now faster than MATLAB. The largest gain is
`detect_creaky_voice` (17 times on `a1`, where MATLAB takes 9 s);
`VAD_Drugman`, `rd_msp` and `get_vq_params` are two to three times
faster, and `iaif_ola` is faster still (next section).

### Sampling rate and signal length

The second benchmark runs seven pipeline stages on the Saarbruecken
Voice Database excerpts, resampled to 8, 16, 44.1 and 50 kHz and cut or
tiled to 1, 2 and 5 s (`tools/bench/bench_svd.R`; the recordings are
clinical data and are not distributed). Each cell is the median over all
lengths and recordings of MATLAB time over covarepr time.

|                 | 8 kHz | 16 kHz | 44.1 kHz | 50 kHz |
|:----------------|------:|-------:|---------:|-------:|
| iaif_ola        |  16.1 |   14.5 |     21.8 |   17.0 |
| gci_sedreams    |   4.9 |    2.2 |      1.6 |    1.4 |
| polarity_reskew |   3.9 |    2.1 |      1.6 |    1.6 |
| iaif_gci        |   3.4 |    1.9 |      1.0 |    0.9 |
| lpcresidual     |   2.7 |    1.9 |      1.5 |    1.5 |
| maxlpresidual   |   2.3 |    1.7 |      1.5 |    1.4 |
| pitch_srh       |   1.6 |    1.3 |      1.2 |    1.2 |

The advantage shrinks as the rate grows, from about 3 times at 8 kHz to
1.4 times at 50 kHz (median over the six stages other than `iaif_ola`).
Higher rates mean higher linear prediction orders and longer transforms.
One plausible reason is that more of the time then goes to FFT and
linear algebra, where MATLAB’s libraries are multi-threaded; this was
not profiled. `iaif_gci` is the one stage that falls below parity at 50
kHz. `iaif_ola` is 14 to 22 times faster at every rate.

## Limits of these comparisons

- **One reference build.** MATLAB R2025b on arm64 macOS. Another MATLAB
  release, or an x86 machine, rounds differently in FFTW and LAPACK; the
  tests also run on Linux and Windows with slightly larger bounds (see
  `helper-bounds.R`).
- **Fixtures are a sample.** They are chosen to reach every branch, not
  to represent a population of recordings. The rate sweep has one speech
  excerpt and one synthetic vowel per rate.
- **Timings are one machine.** Ratios will differ on other hardware,
  with another BLAS, or with MATLAB limited to one thread. The MATLAB
  grid timings carry their release and thread count in
  `tools/matlab/reports/baseline_svd.csv`; the stage baseline
  (`baseline.csv`, committed 2026-12-05) has no version stamp; it was
  recorded on the same Mac.
- **Not accuracy.** This article measures agreement with MATLAB, not
  agreement with the truth. For accuracy against an electroglottograph,
  see `tools/eval/` and `tools/reports/truth_svd.csv`.

## Reproduce

The fidelity snapshot needs the committed fixtures. The rate sweep and
the grid benchmark need the local fixtures under `tests/fixtures-local`;
the MATLAB timings need MATLAB (`tools/matlab/run.sh bench_svd 3000`).
Run these from the package root with an installed, optimised build
(`R CMD INSTALL --library=<lib> .`).

``` r
# Fidelity on the committed fixtures: tools/reports/parity_core.csv
Rscript tools/parity/summary.R tools/reports/parity_core.csv <lib>

# Rate sweep, 8 to 96 kHz: tools/reports/parity_rate_all.csv
Rscript tools/parity/report.R all tools/reports/parity_rate_all.csv

# Timing of the 13 pipeline stages and of the rate and length grid
R_LIBS=<lib> Rscript tools/bench/bench_stages.R     # tools/reports/bench_stages.csv
R_LIBS=<lib> Rscript tools/bench/bench_svd.R        # tools/reports/bench_svd.csv
```
