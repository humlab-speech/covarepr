test_that("lpcresidual matches MATLAB", {
  for_cases("lpcresidual", function(x, fs, f) {
    r <- cvp_lpcresidual(x, f$L, f$shift, f$order)
    res_sens <- gate_expand_frames(f$sens, length(f$res), gate_round(f$L) + 1, gate_round(f$shift))
    expect_conditioned_bound(r$res, f$res, "res", f$case, res_sens)
    expect_conditioned_bound(r$LPCcoeff, f$LPCcoeff, "lpc_coeff", f$case, f$sens)
  })
})
