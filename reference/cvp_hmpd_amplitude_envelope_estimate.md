# HMPD amplitude envelope estimation

For each frame interpolates the log harmonic amplitudes
(`cvp_env_interp`, NaN outside the range, replaced by `amp_def` dB),
optionally normalises by `sqrt(f0)`, and (with `pd_vtf_rm`) removes the
minimum-phase vocal tract phase from the harmonic phases (kept as a
sixth row of `sins`).

## Usage

``` r
cvp_hmpd_amplitude_envelope_estimate(frames, fs, opt)
```

## Arguments

- frames:

  List of frames with `f0` and a 5-row `sins` (DC first), from
  `cvp_sin_analysis`.

- fs:

  Sampling rate in Hz.

- opt:

  List with `dftlen`, `amp_def`, `amp_f0norm` and `pd_vtf_rm`.

## Value

A list with the envelopes `AE` (one row per frame, `dftlen/2 + 1` bins),
the updated `frames`.

## See also

Other HMPD vocoder:
[`cvp_fillf0()`](https://humlab-speech.github.io/covarepr/reference/cvp_fillf0.md),
[`cvp_hlin2hlog()`](https://humlab-speech.github.io/covarepr/reference/cvp_hlin2hlog.md),
[`cvp_hmpd_amplitude_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_amplitude_decompress.md),
[`cvp_hmpd_analysis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_analysis.md),
[`cvp_hmpd_features_compress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_features_compress.md),
[`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md),
[`cvp_hmpd_phase_decompress()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_decompress.md),
[`cvp_hmpd_phase_pdd_correction()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_phase_pdd_correction.md),
[`cvp_hmpd_synthesis()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_synthesis.md),
[`cvp_philin2philog()`](https://humlab-speech.github.io/covarepr/reference/cvp_philin2philog.md)
