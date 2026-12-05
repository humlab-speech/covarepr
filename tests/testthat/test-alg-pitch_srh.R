test_that("pitch_srh matches MATLAB", {
  for_cases("pitch_srh", function(x, fs, f) {
    r <- cvp_pitch_srh(x, fs, f$f0min, f$f0max, f$hop)
    expect_parity(r$F0s, f$F0s, rel = 0, abs = 0)
    expect_parity(r$VUVDecisions, f$VUVDecisions, rel = 0, abs = 0)
    expect_bound(r$SRHVal, f$SRHVal, "srh", f$case)
    expect_parity(r$time, f$time)
  })
})
test_that("an absurd F0 range is an error, not an allocation that gets R killed", {
  x <- fx_load("audio", "syn_vowel")$x[1:3200]
  expect_error(cvp_pitch_srh(x, 16000, 50, 2e6), "^pitch_srh: ")  # kept small so a miss is harmless
  expect_error(cvp_pitch_srh(x, 16000, 50, NaN), "^pitch_srh: ")
  expect_error(cvp_pitch_srh(x, 16000, -Inf, 500), "^pitch_srh: ")
})
