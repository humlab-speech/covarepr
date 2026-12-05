test_that("pitch_srh matches MATLAB", {
  for_cases("pitch_srh", function(x, fs, f) {
    r <- cvp_pitch_srh(x, fs, f$f0min, f$f0max, f$hop)
    expect_parity(r$F0s, f$F0s, rel = 0, abs = 0)
    expect_parity(r$VUVDecisions, f$VUVDecisions, rel = 0, abs = 0)
    expect_parity(r$SRHVal, f$SRHVal)
    expect_parity(r$time, f$time)
  })
})
