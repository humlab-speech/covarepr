# Contract tests for the glottal-model helpers (M4).
test_that("Rd2tetpta maps a valid Rd vector and rejects malformed input", {
  r <- cvp_Rd2tetpta(c(0.5, 1, 2))
  expect_named(r, c("te", "tp", "ta"))
  expect_true(all(vapply(r, length, 0L) == 3L))
  expect_true(all(vapply(r, function(x) all(is.finite(x) & x > 0), TRUE)))
  expect_true(all(diff(r$te) > 0))
  contract_expect_error(cvp_Rd2tetpta(numeric(0)), "Rd2tetpta")
  contract_expect_error(cvp_Rd2tetpta("x"), "Rd2tetpta")
})

test_that("gfm_spec_lf accepts a valid fixture and rejects malformed parameters", {
  case <- fx_cases("gfm_spec_lf")[1]
  f <- fx_load("gfm_spec_lf", case)
  g <- cvp_gfm_spec_lf(as.vector(f$f), f$fs, f$T0, f$Ee, f$te, f$tp, f$ta)
  expect_true(is.numeric(g) && length(g) == length(f$f) || length(g) == length(f$G))
  expect_true(all(is.finite(g)))
  contract_expect_error(cvp_gfm_spec_lf("x", 16000, 0.01, 1, 0.4, 0.5, 0.01), "gfm_spec_lf")
  expect_error(cvp_gfm_spec_lf(100:200, 16000, 0, 1, 0.4, 0.5, 0.01))
})
