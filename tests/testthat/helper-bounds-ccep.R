# complex_cepstrum: max|actual - expected| <= bound * max|expected|. PROPOSED 2026-12-14, awaiting owner approval.
# The log spectrum, unwrapped phase and exp() amplify FFT-level rounding (QUIRKS.md); worst measured over 6 inputs in brackets.
parity_bounds_ccep <- c(complex_cepstrum = 1e-7)   # [4.9e-8, a1]
# macOS arm64 2026-12-30 (helper-bounds.R): 5.4e-8 (a1, CVP_PARITY=full); twice that exceeds 1e-7, which stays.
