test_that("maximum_voiced_frequency matches MATLAB", {
  for_cases("mvf", function(x, fs, f) {
    run <- function() suppressWarnings(cvp_maximum_voiced_frequency(x, fs, as.vector(f$f0), as.vector(f$t)))
    if (nzchar(f$err)) return(expect_error(run(), "^maximum_voiced_frequency: ", info = f$case))
    r <- run()
    for (k in c("AS_IHPC", "AS_IHPC_ICPC", "AS", "IHPC", "ICPC")) expect_parity(r[[k]], as.vector(f[[k]]), label = paste(f$case, k))
  }, error = "^maximum_voiced_frequency: ")
})

test_that("maximum_voiced_frequency errors where MATLAB indexes out of range", {
  x <- sin(2 * pi * 120 * (0:15999) / 16000)
  expect_error(cvp_maximum_voiced_frequency(x, 16000, 5, 0.5), "^maximum_voiced_frequency: ")   # f0 < 11 Hz
  expect_error(cvp_maximum_voiced_frequency(x, 16000, 3000, 0.5), "^maximum_voiced_frequency: ")  # no harmonic below fs/2
  expect_error(cvp_maximum_voiced_frequency(x, 16000, 120, numeric(0)), "^maximum_voiced_frequency: ")
})
