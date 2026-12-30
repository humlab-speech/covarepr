# The wrapper release gate: superassp-covarepr's wrapper goldens, checked at the wrapper's default
# tolerance (|actual - expected| <= 1e-10 * |expected| + 1e-12 per element).
# Core cases: a1_win_44k_16 (iaif_gci + get_vq_params) and vad_a1_8k. CVP_PARITY=full adds the
# other eight VAD goldens from tests/fixtures-local/wrapper.
# Remaining gaps above the default tolerance; each bound is twice the measured worst error, to catch a regression
# without hiding a new failure. On macOS arm64 (cvp_exact_platform()) only a1_win_44k_16 H1H2 remains (2.86e-11:
# firls(828) Cholesky, QUIRKS.md "Numerics"); the VAD posteriors are within 4.9e-14 since resample is exact.
# Linux and Windows keep the earlier 14 entries (measured after the FFTW backend, before Task 9).
wrapper_gaps <- if (cvp_exact_platform()) list(
  list(case = "a1_win_44k_16", output = "H1H2", abs = 5.73e-11)
) else list(
  list(case = "a1_win_44k_16", output = "H1H2", abs = 5.81e-11),
  list(case = "vad_a1_8k", output = "vad_final", abs = 5.80e-09),
  list(case = "vad_a1_8k", output = "vad_sadjadi", abs = 4.55e-09),
  list(case = "vad_a1_8k", output = "vad_new", abs = 2.13e-09),
  list(case = "vad_a32b_win_44k_32", output = "vad_final", abs = 1.58e-10),
  list(case = "vad_a32b_win_44k_32", output = "vad_sadjadi", abs = 3.38e-10),
  list(case = "vad_a64b_win_44k_24", output = "vad_final", abs = 1.58e-10),
  list(case = "vad_a64b_win_44k_24", output = "vad_sadjadi", abs = 3.38e-10),
  list(case = "vad_creak_8k", output = "vad_final", abs = 1.11e-10),
  list(case = "vad_creak_8k", output = "vad_sadjadi", abs = 4.92e-11),
  list(case = "vad_creak_8k", output = "vad_new", abs = 1.44e-10),
  list(case = "vad_vowel_12k", output = "vad_final", abs = 4.50e-10),
  list(case = "vad_vowel_12k", output = "vad_sadjadi", abs = 1.88e-09),
  list(case = "vad_vowel_12k", output = "vad_new", abs = 9.73e-10)
)
wrapper_tol <- function(actual, expected, case, output) {
  label <- paste(case, output)
  hit <- Filter(function(g) g$case == case && g$output == output, wrapper_gaps)
  if (length(hit)) {
    expect_parity(actual, expected, rel = 1e-10, abs = hit[[1]]$abs, label = label)
  } else {
    expect_parity(actual, expected, rel = 1e-10, abs = 1e-12, label = label)
  }
}

test_that("wrapper goldens include the a1_win_44k_16 and VAD core cases", {
  cases <- fx_cases("wrapper")
  expect_true(all(c("a1_win_44k_16", "vad_a1_8k") %in% cases))
})

test_that("wrapper VQ and IAIF outputs meet the release-gate bounds", {
  f <- fx_load("wrapper", "a1_win_44k_16")
  gci_s <- f$gci / f$fs
  ia <- cvp_iaif_gci(f$polarity * f$x, f$fs, gci_s)
  wrapper_tol(ia$g, f$iaif_gci_g, "a1_win_44k_16", "iaif_gci_g")
  vq <- cvp_get_vq_params(ia$g, ia$gd, f$fs, gci_s)
  for (nm in c("NAQ", "QOQ", "H1H2", "HRF", "PSP")) {
    wrapper_tol(vq[[nm]][, 2], f[[nm]], "a1_win_44k_16", nm)
  }
})

test_that("wrapper VAD outputs meet the release-gate bounds", {
  for (case in fx_cases("wrapper")) {
    f <- fx_load("wrapper", case)
    if (is.null(f$vad_final)) next
    v <- suppressWarnings(cvp_vad_drugman(f$x, f$fs))
    for (p in list(c("vad_final", "Outs_Final"), c("vad_mfcc", "Outs_MFCC"),
                   c("vad_sadjadi", "Outs_Sadjadi"), c("vad_new", "Outs_New"))) {
      wrapper_tol(v[[p[2]]], f[[p[1]]], case, p[1])
    }
  }
})
