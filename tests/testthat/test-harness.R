test_that("MATLAB fixtures round-trip", {
  f <- fx_load("selftest", "basic")
  expect_identical(f$v, c(1, NaN, Inf, -Inf, pi))
  expect_identical(f$m, matrix(c(8,3,4, 1,5,9, 6,7,2), 3))
  expect_identical(f$z, c(1+2i, 3-4i))
  expect_identical(f$s, "high")
  expect_length(f$e, 0)
})
test_that("expect_parity rejects mismatches", {
  expect_failure(expect_parity(c(1, 2), c(1, 2 + 1e-6)))
  expect_failure(expect_parity(c(1, 0), c(1, NaN)))
  expect_failure(expect_parity(c(1, 2), c(1, 2, 3)))
  expect_success(expect_parity(c(1, NaN), c(1 + 1e-13, NaN)))
})
