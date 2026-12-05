test_that("maxlpresidual matches MATLAB", {
  for_cases("maxlpresidual", function(x, fs, f) expect_parity(cvp_maxlpresidual(x, fs, f$order), f$res))
})
