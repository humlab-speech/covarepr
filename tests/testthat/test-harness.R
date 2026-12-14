test_that("MATLAB fixtures round-trip", {
  f <- fx_load("selftest", "basic")
  expect_identical(f$v, c(1, NaN, Inf, -Inf, pi))
  expect_identical(f$m, matrix(c(8, 3, 4, 1, 5, 9, 6, 7, 2), 3))
  expect_identical(f$z, c(1 + 2i, 3 - 4i))
  expect_identical(f$s, "high")
  expect_length(f$e, 0)
})
test_that("expect_parity rejects mismatches", {
  expect_failure(expect_parity(c(1, 2), c(1, 2 + 1e-6)))
  expect_failure(expect_parity(c(1, 0), c(1, NaN)))
  expect_failure(expect_parity(c(1, 2), c(1, 2, 3)))
  expect_success(expect_parity(c(1, NaN), c(1 + 1e-13, NaN)))
})

test_that("a parity bound is a fraction of the reference peak, and exceptions are per case", {
  e <- c(0.001, -2)
  expect_success(expect_bound(e + c(1.9e-8, 0), e, "res"))
  expect_failure(expect_bound(e + c(2.1e-8, 0), e, "res"))
  expect_failure(expect_bound(e + c(1e-5, 0), e, "gci_g", "syn_vowel__default"))
  expect_success(expect_bound(e + c(1e-5, 0), e, "gci_g", "syn_dc__pipeline"))
  expect_failure(expect_bound(c(e[1], NA), e, "res"))
})
test_that("GCIs are exact outside the listed cases, and listed cases cannot get worse", {
  e <- as.numeric(1:50)
  one <- replace(e, 3, 0); two <- replace(one, 4, 0)
  expect_failure(expect_gci(one, e, "syn_vowel__med_p0_m1"))
  expect_success(expect_gci(one, e, "arctic_bdl1__med_p0_m1"))
  expect_failure(expect_gci(two, e, "arctic_bdl1__med_p0_m1"))
  expect_failure(expect_gci(one[-1], e, "arctic_bdl1__med_p0_m1"))
})

test_that("parity_stats reports the error shape and location-free summary", {
  s <- parity_stats(c(1, 2, 3), c(1, 2, 3))
  expect_identical(s$n, 3L)
  expect_identical(s$n_diff, 0L)
  expect_identical(s$bit_exact, 1)
  expect_identical(s$max_rel_peak, 0)
  expect_identical(s$p99, 0)

  s <- parity_stats(c(1, 2.5, 3), c(1, 2, 3))
  expect_identical(s$n_diff, 1L)
  expect_equal(s$max_rel_peak, 0.5 / 3)
  expect_lt(s$bit_exact, 1)

  s <- parity_stats(c(1, NA, 3), c(1, 2, 3))
  expect_identical(s$n_diff, 1L)
  expect_identical(s$bit_exact, 2 / 3)

  s <- parity_stats(1:2, 1:3)
  expect_identical(s$note, "shape")
})

test_that("old fixtures are core and metadata is read", {
  f <- fx_load("polarity_reskew", "a1__plain")
  expect_identical(fx_tier_of(f), "core")
  expect_identical(fx_meta(f), list())
})
