test_that("lpcresidual matches MATLAB", {
  for_cases("lpcresidual", function(x, fs, f) {
    r <- cvp_lpcresidual(x, f$L, f$shift, f$order)
    expect_bound(r$res, f$res, "res", f$case)
    expect_bound(r$LPCcoeff, f$LPCcoeff, "lpc_coeff", f$case)
  })
})
