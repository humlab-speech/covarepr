test_that("lpcresidual matches MATLAB", {
  for_cases("lpcresidual", function(x, fs, f) {
    r <- cvp_lpcresidual(x, f$L, f$shift, f$order)
    expect_parity(r$res, f$res)
    expect_parity(r$LPCcoeff, f$LPCcoeff)
  })
})
