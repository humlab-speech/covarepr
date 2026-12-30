# hspec2spec, hspec2fwcep, fwcep2hspec (tests/fixtures/hspec, 9 cases): max|actual - expected| <= bound * max|expected|.
# macOS arm64 2026-12-30: hspec2spec (copies and conjugates) is identical to MATLAB; the other two differ by
# 1 ulp-level rounding of the peak (worst 1.13e-16 hspec2fwcep, fs8k; 1.42e-16 fwcep2hspec, std), bound twice that.
# Elsewhere (Linux, Windows, CRAN, CVP_EXACT=0): 1e-12 of the peak, not measured there.
parity_bounds_hspec <- if (cvp_exact_platform()) {
  c(hspec2spec = 0, hspec2fwcep = 2.3e-16, fwcep2hspec = 2.9e-16)
} else c(hspec2spec = 1e-12, hspec2fwcep = 1e-12, fwcep2hspec = 1e-12)
