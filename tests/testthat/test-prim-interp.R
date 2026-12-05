test_that("interpolation matches MATLAB", {
  for (case in fx_cases("interp")) {
    f <- fx_load("interp", case)
    r <- if (f$fn == "interp1q") cvp_interp1q(f$x, f$y, f$xi) else switch(f$mode,
      default = cvp_interp1(f$x, f$y, f$xi, f$method),
      extrap = cvp_interp1(f$x, f$y, f$xi, f$method, extrap = TRUE),
      fill = cvp_interp1(f$x, f$y, f$xi, f$method, fill = 0))
    expect_parity(r, f$r)
  }
})
test_that("invalid knots are errors", {
  expect_error(cvp_interp1(c(1, 1, 2), 1:3, 1.5), "interp1: ")
  expect_error(cvp_interp1(1, 1, 1.5), "interp1: ")
  expect_error(cvp_interp1(1:3, 1:2, 1.5), "interp1: ")
})
