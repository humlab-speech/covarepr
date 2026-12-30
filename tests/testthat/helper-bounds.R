# Parity bounds for outputs that cannot be matched to the last digits (causes: QUIRKS.md).
# max|actual - expected| <= bound * max|expected|, each bound just above the largest error
# measured over the committed and full-length fixtures. Approved by the owner 2026-12-05.
# Do not raise one without asking. Everything not named here keeps expect_parity's default.
# Two sets since 2026-12-30. On macOS arm64 (cvp_exact_platform(), helper-0-platform.R) FFTs, elementary functions,
# sum, filter, firls and resample follow MATLAB bit for bit; there a bound is twice the worst error measured with
# CVP_PARITY=full (in brackets) where that is below the earlier bound, 0 where every case is identical; ola_ag and
# dct/idct (and complex_cepstrum, vad_harm, Rd, Rd_conf, hmpd_pdd in the family files) keep the earlier value.
# Linux, Windows, CRAN and CVP_EXACT=0 use the earlier bounds (second set; helper-0-platform.R).
parity_bounds <- if (cvp_exact_platform()) c(
  res = 0, lpc_coeff = 0, maxlp_res = 0,   # identical on all 70, 38 and 38 comparisons
  srh = 2.3e-15,      # [1.1e-15]
  mbs = 8.3e-6,       # [4.1e-6, a1__med_p1_m0]
  iaif_g = 1.5e-10, iaif_dg = 1.6e-10, iaif_a = 2.2e-9, iaif_ag = 3.6e-9,   # [7.4e-11, 7.7e-11, 1.08e-9, 1.77e-9]
  gci_g = 1.9e-10, gci_gd = 1.8e-10, gci_a = 9.2e-10, gci_ag = 9.2e-10,     # [9.4e-11, 8.8e-11, 4.57e-10, 4.56e-10]
  ola_g = 2.6e-9, ola_gd = 2e-10, ola_a = 9.5e-9,                           # [1.30e-9, 9.8e-11, 4.74e-9]
  ola_ag = 3e-8,      # [2.02e-8, cresc__long]: twice that exceeds the earlier bound, which stays
  dct = 1e-13, idct = 1e-13   # earlier value kept; measured max |diff|/peak 2.7e-15 (dct) and 6.7e-16 (idct)
) else c(
  res = 1e-8,         # LPC residual (lpcresidual, gci_sedreams, chain)
  lpc_coeff = 3e-8,   # lpcresidual's coefficients
  maxlp_res = 7e-10,
  srh = 2e-9,
  mbs = 2e-5,         # gci_sedreams MeanBasedSignal (macOS worst 9e-6; Linux gcc worst 1.31e-5)
  iaif_g = 4e-9, iaif_dg = 4e-9, iaif_a = 4e-9, iaif_ag = 4e-9,
  gci_g = 2e-9, gci_gd = 2e-9, gci_a = 2e-9, gci_ag = 2e-9,       # iaif_gci, chain (Windows gcc worst 1.11e-9)
  ola_g = 3e-8, ola_gd = 3e-8, ola_a = 3e-8, ola_ag = 3e-8,
  dct = 1e-13, idct = 1e-13   # measured max |diff|/peak 2.7e-15 (dct) and 6.7e-16 (idct)
)
# A constant signal through iaif_gci is ill-conditioned: 1-ulp input noise moves our own output as much.
# On macOS arm64 syn_dc is identical to MATLAB and needs no exception.
parity_exceptions <- if (cvp_exact_platform()) list(
  # 50 kHz SVD excerpts: [mbs 9.6e-6, h1029_a_50k__med_p1_m0; gci_ag 2.0e-9, h1029_phrase_50k__pipeline]
  list(case = "_50k__", bounds = c(mbs = 2e-5, gci_ag = 4.1e-9))
) else list(
  list(case = "^syn_dc__", bounds = c(gci_g = 3e-4, gci_gd = 1e-3, gci_a = 1e-3, gci_ag = 5e-4)),
  # Approved by owner 2026-12-07 (computed 50 kHz designs; mbs worst 5.7e-5, gci_ag 8.7e-9). Tightened by
  # owner 2026-12-23 after 50 kHz was tabulated in 0.2.1: mbs worst 2.2e-5 (macOS arm64); gci_ag unchanged.
  list(case = "_50k__", bounds = c(mbs = 3e-5, gci_ag = 1e-8))
)
# GCIs that differ in forced-parameter cases: case, number of GCIs in MATLAB's answer, most that may differ.
# Forced syn_pulse GCIs are rounding noise on a flat signal (QUIRKS.md); Linux gcc differs on 57/59, so the
# two short cases assert length while the longer ones retain the existing count bound.
# On macOS arm64 every committed/full GCI is identical; only the local high-rate diagnostic case keeps one raw exception.
# `rate_chain_speech_96000` is a local diagnostic case: one raw GCI shifts by 7 samples at the
# 96 kHz threshold while the final VUV-filtered GCI list is identical.
gci_exceptions <- if (cvp_exact_platform()) {
  data.frame(case = "rate_chain_speech_96000", n = 35, differ = 1)
} else data.frame(
  case = c("arctic_bdl1__med_p0_m1", "syn_pulse__f120_p0_m0", "syn_pulse__f120_p0_m0",
           "syn_pulse__med_p0_m0", "syn_pulse__med_p0_m0", "cresc__f120_p0_m0",
           "rate_chain_speech_96000"),
  n = c(50, 59, 119, 59, 119, 2667, 35),
  differ = c(1, 59, 79, 59, 79, 1, 1)
)
# Notes: Linux and Windows x86_64 gcc produce slightly larger libm/FFT rounding differences than macOS
# arm64; the second set includes those measurements, with the failing cases annotated inline.
# Families add their own objects in helper-bounds-<family>.R, named parity_bounds_<family> (named numeric
# vector) and parity_exceptions_<family> (list like parity_exceptions); no shared file to edit.
all_bounds <- function() {
  e <- environment(all_bounds)
  nm <- grep("^parity_bounds(_|$)", ls(e), value = TRUE)
  unlist(lapply(unname(mget(nm, e)), as.list), recursive = FALSE)
}
all_exceptions <- function() {
  e <- environment(all_bounds)
  nm <- grep("^parity_exceptions(_|$)", ls(e), value = TRUE)
  unlist(unname(mget(nm, e)), recursive = FALSE)
}
expect_bound <- function(actual, expected, output, case = "") {
  tol <- all_bounds()[[output]]
  for (x in all_exceptions()) if (grepl(x$case, case) && output %in% names(x$bounds)) tol <- x$bounds[[output]]
  m <- Mod(as.vector(expected))
  expect_parity(actual, expected, rel = 0, abs = tol * max(0, m[is.finite(m)]), label = paste(case, output))
}
expect_gci <- function(actual, expected, case) {
  x <- gci_exceptions[gci_exceptions$case == case & gci_exceptions$n == length(expected), ]
  if (!nrow(x)) return(expect_parity(actual, expected, rel = 0, abs = 0, label = paste(case, "gci")))
  differ <- if (length(actual) == length(expected)) sum(actual != expected) else Inf
  testthat::expect(isTRUE(differ <= x$differ), sprintf("%s: %s GCIs differ, %d allowed", case, differ, x$differ))
}
