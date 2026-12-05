test_that("gci_sedreams matches MATLAB", {
  for_cases("gci_sedreams", function(x, fs, f) {
    r <- cvp_gci_sedreams(x, fs, f$f0mean, f$polarity, f$maxlp == 1)
    expect_parity(r$gci, f$gci, rel = 0, abs = 0)
    if (!is.null(f$MeanBasedSignal)) {
      expect_parity(r$MeanBasedSignal, f$MeanBasedSignal)
      expect_parity(r$res, f$res)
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
