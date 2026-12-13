test_that("recorded MATLAB draws are replayed in order", {
  f <- fx_load("rng", "shim")
  r <- cvp_rng_test(4, f$u[1:4], f$n[1:4])
  expect_identical(r$u, f$u[1:4])
  expect_identical(r$n, f$n[1:4])
  # the fixture's draws are what MATLAB's rand/randn returned (column-major)
  expect_identical(f$u, as.vector(f$r))
  expect_identical(f$n, as.vector(f$q))
})
test_that("the shim logs the draws of toolbox-free MATLAB code", {
  f <- fx_load("rng", "replacezeros")
  idx <- which(f$y != 0 & abs(f$y) < 1e-10)
  expect_equal(f$y[idx], .Machine$double.eps * f$u)
})
test_that("without recordings R's generator is used and set.seed works", {
  set.seed(11); a <- cvp_rng_test(5, numeric(), numeric())
  set.seed(11); b <- cvp_rng_test(5, numeric(), numeric())
  expect_identical(a, b)
  expect_true(all(a$u > 0 & a$u < 1))
})
test_that("exhausted recordings are an error, not silent reuse", {
  expect_error(cvp_rng_test(3, c(.1, .2), c(0, 1, 2)), "rng: recorded uniform draws exhausted")
})
