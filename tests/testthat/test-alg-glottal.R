test_that("Rd2tetpta matches MATLAB", {
  f <- fx_load("Rd2tetpta", "std")
  r <- cvp_Rd2tetpta(as.vector(f$Rd))
  expect_parity(r$te, as.vector(f$te)); expect_parity(r$tp, as.vector(f$tp)); expect_parity(r$ta, as.vector(f$ta))
  expect_error(cvp_Rd2tetpta("a"), "^Rd2tetpta: ")
})
test_that("gfm_spec_lf matches MATLAB", {
  for (case in fx_cases("gfm_spec_lf")) {
    f <- fx_load("gfm_spec_lf", case)
    expect_parity(cvp_gfm_spec_lf(as.vector(f$f), f$fs, f$T0, f$Ee, f$te, f$tp, f$ta), as.vector(f$G), label = case)
  }
  expect_error(cvp_gfm_spec_lf(100, 16000, 0.01, 1, 0.4, 0.5, 0.01), "^gfm_spec_lf: ")
})
