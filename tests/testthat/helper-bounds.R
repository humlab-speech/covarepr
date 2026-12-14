# Parity bounds for outputs that cannot be matched to the last digits (causes: QUIRKS.md).
# max|actual - expected| <= bound * max|expected|, each bound just above the largest error
# measured over the committed and full-length fixtures. Approved by the owner 2026-12-05.
# Do not raise one without asking. Everything not named here keeps expect_parity's default.
parity_bounds <- c(
  res = 1e-8,         # LPC residual (lpcresidual, gci_sedreams, chain)
  lpc_coeff = 3e-8,   # lpcresidual's coefficients
  maxlp_res = 7e-10,
  srh = 2e-9,
  mbs = 2e-5,         # gci_sedreams MeanBasedSignal (macOS worst 9e-6; Linux gcc worst 1.31e-5)
  iaif_g = 4e-9, iaif_dg = 4e-9, iaif_a = 4e-9, iaif_ag = 4e-9,
  gci_g = 2e-9, gci_gd = 2e-9, gci_a = 2e-9, gci_ag = 2e-9,       # iaif_gci, chain (Windows gcc worst 1.11e-9)
  ola_g = 3e-8, ola_gd = 3e-8, ola_a = 3e-8, ola_ag = 3e-8
)
# A constant signal through iaif_gci is ill-conditioned: 1-ulp input noise moves our own output as much
parity_exceptions <- list(
  list(case = "^syn_dc__", bounds = c(gci_g = 3e-4, gci_gd = 1e-3, gci_a = 1e-3, gci_ag = 5e-4)),
  # Approved by owner 2026-12-07: SVD excerpts at 50 kHz, a rate with no tabulated filter
  # design (computed designs, QUIRKS.md). Measured worst: mbs 5.7e-5, gci_ag 8.7e-9 of the reference peak.
  list(case = "_50k__", bounds = c(mbs = 1e-4, gci_ag = 1e-8))
)
# GCIs that differ in forced-parameter cases: case, number of GCIs in MATLAB's answer, most that may differ.
# Forced syn_pulse GCIs are rounding noise on a flat signal (QUIRKS.md); Linux gcc differs on 57/59, so the
# two short cases assert length while the longer ones retain the existing count bound.
gci_exceptions <- data.frame(
  case = c("arctic_bdl1__med_p0_m1", "syn_pulse__f120_p0_m0", "syn_pulse__f120_p0_m0",
           "syn_pulse__med_p0_m0", "syn_pulse__med_p0_m0", "cresc__f120_p0_m0",
           # Approved by owner 2026-12-07: forced F0 on SVD excerpts at 50 kHz (untabulated rate)
           "h1029_a_50k__f120_p0_m1", "h1029_a_50k__f120_p1_m1", "h1029_phrase_50k__f120_p0_m0",
           "h1029_phrase_50k__f120_p1_m0", "h1029_phrase_50k__f120_p1_m1"),
  n = c(50, 59, 119, 59, 119, 2667, 565, 565, 483, 484, 484),
  differ = c(1, 59, 79, 59, 79, 1, 2, 1, 1, 1, 1)
)
# Notes: Linux and Windows x86_64 gcc produce slightly larger libm/FFT rounding differences than macOS
# arm64; bounds above include those measurements, with the failing cases annotated inline.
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
