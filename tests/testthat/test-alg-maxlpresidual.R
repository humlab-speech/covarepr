test_that("maxlpresidual matches MATLAB", {
  for_cases("maxlpresidual", function(x, fs, f) expect_bound(cvp_maxlpresidual(x, fs, f$order), f$res, "maxlp_res", f$case))
})
