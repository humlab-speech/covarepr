test_that("filtering and smoothing match MATLAB", {
  for (case in fx_cases("filter")) {
    f <- fx_load("filter", case)
    if (f$fn == "exact") {
      expect_identical(cvp_filter(f$b, f$a, f$x), f$y)
      next
    }
    r <- switch(f$fn,
      filter = cvp_filter(f$b, f$a, f$x),
      filtfilt = cvp_filtfilt(f$b, f$a, f$x),
      medfilt1 = cvp_medfilt1(f$x, f$n),
      smooth = cvp_smooth(f$x, f$n))
    expect_parity(r, f$y)
  }
})
test_that("too-short filtfilt input is an error", {
  expect_error(cvp_filtfilt(c(1, 1, 1, 1, 1) / 5, 1, rnorm(12)), "filtfilt: ")
  expect_error(cvp_filtfilt(c(1, 1), 1, numeric(0)), "filtfilt: ")
})
test_that("empty input and matrix shape", {
  expect_length(cvp_medfilt1(numeric(0), 5), 0)
  expect_length(cvp_filter(1, 1, numeric(0)), 0)
  m <- matrix(as.numeric(1:60), 20, 3)
  expect_identical(dim(cvp_filter(c(1, 1), 1, m)), dim(m))
  expect_identical(dim(cvp_filtfilt(c(1, 1), 1, m)), dim(m))
  expect_identical(dim(cvp_medfilt1(m, 5)), dim(m))
  expect_null(dim(cvp_filtfilt(c(1, 1), 1, as.numeric(1:20))))
})
test_that("zero leading denominator is an error", {
  expect_error(cvp_filter(1, c(0, 1), 1:3), "filter: ")
})
