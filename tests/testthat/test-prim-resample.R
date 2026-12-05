test_that("FIR least squares, Kaiser window and resample match MATLAB", {
  for (case in fx_cases("resample")) {
    f <- fx_load("resample", case)
    switch(f$fn,
      firls = expect_parity(cvp_firls(f$N, f$F, f$A, f$W), f$h),
      kaiser = expect_parity(cvp_kaiser(f$n, f$beta), f$w),
      resample = {
        r <- cvp_resample_filter(f$p, f$q)
        expect_parity(r, f$h)
        expect_parity(cvp_resample(f$x, f$p, f$q), f$y)
      },
      resample_small = expect_parity(cvp_resample(f$x, f$p, f$q), f$y),
      error = expect_error(cvp_resample(f$x, f$p, f$q), "resample: "),
      audio = {
        a <- fx_load("audio", f$id)
        expect_parity(cvp_resample(a$x, 16000, a$fs), f$y)
      },
      fail("unknown fixture kind"))
  }
})
test_that("invalid ratios are errors", {
  expect_error(cvp_resample(1:10, 0, 1), "resample: ")
})
