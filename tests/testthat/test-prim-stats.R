test_that("statistics and scalar helpers match MATLAB", {
  for (case in fx_cases("stats")) {
    f <- fx_load("stats", case)
    info <- case
    switch(f$fn,
      basic = {
        expect_parity(cvp_median(f$x), f$median)
        expect_identical(cvp_std(f$x), as.numeric(f$std))            # var.m order: cvp::sum
        expect_identical(cvp_skewness(f$x), as.numeric(f$skewness))  # nanmean order, .^3 = fdlibm pow
        expect_parity(cvp_mag2db(abs(f$x)), f$mag2db)
      },
      unwrap = expect_parity(cvp_unwrap(f$x), f$y),
      wrap = expect_parity(cvp_wrap(f$x), f$y),
      polyfit = expect_parity(cvp_polyfit(f$x, f$y, f$n), f$p),
      frq2mel = expect_parity(cvp_frq2mel(f$x), f$y),
      zerocros = expect_parity(cvp_zerocros_b(f$x), f$t),
      fail("unknown fixture kind"))
  }
})
test_that("empty input gives NaN, not a crash", {
  expect_true(is.nan(cvp_median(numeric(0))))
  expect_true(is.nan(cvp_std(numeric(0))))
  expect_length(cvp_unwrap(numeric(0)), 0)
})
