test_that("maxlpresidual matches MATLAB", {
  for_cases("maxlpresidual", function(x, fs, f) {
    res <- cvp_maxlpresidual(x, fs, f$order)
    res_sens <- gate_expand_frames(f$sens, length(res), gate_round(25 / 1000 * fs) + 1, gate_round(10 / 1000 * fs))
    expect_conditioned_bound(res, f$res, "maxlp_res", f$case, res_sens)
  })
})
