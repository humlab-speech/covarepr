# Contract and edge tests for formant and feature-extraction wrappers (M2/M6).
test_that("formant_CGDZP and vowel-space helpers enforce shape and argument contracts", {
  fs <- 16000
  w <- contract_vowel(fs, 0.5, 120)
  r <- cvp_formant_cgdzp(w, fs)
  expect_named(r, c("formantPeaks", "t_analysis"))
  expect_true(is.matrix(r$formantPeaks) && ncol(r$formantPeaks) >= 4)
  expect_true(all(is.finite(r$formantPeaks)) && all(is.finite(r$t_analysis)))
  short <- cvp_formant_cgdzp(w[1:100], fs)
  expect_true(length(short$formantPeaks) == 0)
  contract_expect_error(cvp_formant_cgdzp("x", fs), "formant_CGDZP")
  expect_error(cvp_formant_cgdzp(w, fs, frameSize = 0), "frame size")

  fd <- matrix(c(500, 1500, 400, 1200, 700, 1800, 300, 1000), ncol = 2, byrow = TRUE)
  vs <- suppressWarnings(cvp_get_vowel_space(fd, gender = 1))
  expect_named(vs, c("ratio", "centroids"))
  expect_true(is.finite(vs$ratio))
  contract_expect_error(cvp_get_vowel_space("x"), "getVowelSpace")
  contract_expect_error(cvp_get_vowel_space(fd, gender = 3), "getVowelSpace")
  contract_expect_error(cvp_get_vowel_space(fd, gender = 1, mode = "bad"), "getVowelSpace")
})

test_that("complex cepstrum, group delay and maximum voiced frequency have valid contracts", {
  fs <- 16000
  w <- contract_vowel(fs, 0.5, 120)
  gci <- seq(0.01, 0.49, by = 1 / 120)
  n <- length(gci)
  gs <- cvp_complex_cepstrum(w, fs, gci, rep(120, n), rep(1, n))
  expect_length(gs, length(w))
  expect_true(all(is.finite(gs)))
  contract_expect_error(cvp_complex_cepstrum("x", fs, gci, rep(120, n), rep(1, n)), "complex_cepstrum")

  mgd <- cvp_modified_group_delay_feature(w, fs)
  expect_named(mgd, c("grp_phase", "cep", "ts"))
  expect_true(is.matrix(mgd$grp_phase) && is.matrix(mgd$cep))
  expect_true(all(is.finite(mgd$cep)))
  contract_expect_error(cvp_modified_group_delay_feature(w[1:100], fs), "modified_group_delay_feature")
  contract_expect_error(cvp_modified_group_delay_feature("x", fs), "modified_group_delay_feature")

  tm <- seq(0.01, 0.2, by = 0.01)
  mvf <- cvp_maximum_voiced_frequency(w, fs, rep(120, length(tm)), tm)
  expect_named(mvf, c("AS_IHPC", "AS_IHPC_ICPC", "AS", "IHPC", "ICPC"))
  expect_true(all(vapply(mvf, length, 0L) == length(tm)))
  contract_expect_error(cvp_maximum_voiced_frequency("x", fs, rep(120, length(tm)), tm), "maximum_voiced_frequency")
  contract_expect_error(cvp_maximum_voiced_frequency(w, fs, rep(120, length(tm)), "x"), "maximum_voiced_frequency")
})

test_that("formant extraction and per-file feature extraction expose stable interfaces", {
  fs <- 16000
  w <- contract_vowel(fs, 0.5, 120)
  fe <- suppressWarnings(cvp_covarep_formant_extraction(w, fs, 0.02))
  expect_named(fe, c("formants", "vowelSpace", "time"))
  expect_identical(nrow(fe$formants), length(fe$time))
  expect_true(all(is.finite(fe$time)))
  contract_expect_error(cvp_covarep_formant_extraction(w, fs, 0), "COVAREP_formant_extraction")
  contract_expect_error(cvp_covarep_formant_extraction(w[1:50], fs), "COVAREP_formant_extraction")

  set.seed(1)
  pf <- suppressWarnings(cvp_covarep_feature_formant_extraction_perfile(w, fs,
    list(features = c("f0", "VUV"), gender = 0)))
  expect_true(all(c("time", "f0", "VUV") %in% names(pf)))
  expect_gte(nrow(pf), 2L)
  expect_true(is.finite(pf$time[1]))
  set.seed(1)
  pf2 <- suppressWarnings(cvp_covarep_feature_formant_extraction_perfile(w, fs,
    list(features = c("f0", "VUV"), gender = 0, start = 0.1, stop = 0.35)))
  expect_true(min(pf2$time) >= 0.1 - 1e-9 && max(pf2$time) <= 0.35 + 1e-9)

  contract_expect_error(cvp_covarep_feature_formant_extraction_perfile(w, fs, list(F0max = 400)), "COVAREP_feature_formant_extraction_perfile")
  contract_expect_error(cvp_covarep_feature_formant_extraction_perfile(w, fs, list(gender = 3)), "COVAREP_feature_formant_extraction_perfile")
  contract_expect_error(cvp_covarep_feature_formant_extraction_perfile(w, fs, list(features = "bad")), "COVAREP_feature_formant_extraction_perfile")
  contract_expect_error(cvp_covarep_feature_formant_extraction_perfile("x", fs), "COVAREP_feature_formant_extraction_perfile")
})

test_that("the public feature-extraction wrapper returns the documented matrix layout", {
  f <- fx_load("COVAREP_feature_extraction", "std")
  set.seed(1)
  r <- suppressWarnings(cvp_covarep_feature_extraction(as.vector(f$x), f$fs, f$sample_rate))
  expect_named(r, c("features", "time"))
  expect_identical(colnames(r$features), covarepr:::.cfe_names)
  expect_identical(nrow(r$features), length(r$time))
  expect_true(all(is.finite(r$features)))
  contract_expect_error(cvp_covarep_feature_extraction(as.vector(f$x), f$fs, 0), "COVAREP_feature_extraction")
  expect_error(cvp_covarep_feature_extraction(numeric(100), f$fs))
})
