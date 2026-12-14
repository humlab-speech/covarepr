test_that("formant_CGDZP matches MATLAB", {
  for_cases("formant_cgdzp", function(x, fs, f) {
    r <- cvp_formant_cgdzp(x, fs, f$fsize, f$fshift)
    expect_equal(length(r$t_analysis), length(f$t), info = f$case)
    if (length(f$t)) {
      expect_parity(r$t_analysis, f$t, label = paste(f$case, "t"))
      expect_identical(unname(r$formantPeaks), unname(matrix(f$formantPeaks, nrow = length(f$t))), info = f$case)   # whole Hz, exact
    } else expect_equal(length(r$formantPeaks), 0L)
  }, error = "^formant: ")
})
