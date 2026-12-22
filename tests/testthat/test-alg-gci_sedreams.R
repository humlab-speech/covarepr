test_that("gci_sedreams matches MATLAB", {
  for_cases("gci_sedreams", function(x, fs, f) {
    r <- cvp_gci_sedreams(x, fs, f$f0mean, f$polarity, f$maxlp == 1)
    expect_gci_gated(r$gci, f$gci, f$case, f$sens)
    if (!is.null(f$MeanBasedSignal)) {
      expect_conditioned_bound(r$MeanBasedSignal, f$MeanBasedSignal, "mbs", f$case, f$sens)
      res_sens <- gate_expand_frames(f$sens, length(r$res), gate_round(25 / 1000 * fs) + 1, gate_round(5 / 1000 * fs))
      expect_conditioned_bound(r$res, f$res, "res", f$case, res_sens)
    }
  })
})
test_that("no voiced frames is a clear error", {
  x <- fx_load("audio", "syn_vowel")$x
  expect_error(cvp_gci_sedreams(x, 16000, NaN, 1), "^gci_sedreams: ")
  expect_error(cvp_gci_sedreams(x, 16000, 0, 1), "^gci_sedreams: ")
})
test_that("an untabulated sampling rate is flagged", {
  x <- fx_load("audio", "syn_vowel")$x
  expect_warning(cvp_gci_sedreams(x, 24000, 120, 1), "parity")
})
test_that("50 kHz (Saarbruecken Voice Database) uses MATLAB's tabulated design", {
  x <- cvp_resample(fx_load("audio", "syn_vowel")$x, 25, 8)
  expect_no_warning(cvp_gci_sedreams(x, 50000, 120, 1))
})
