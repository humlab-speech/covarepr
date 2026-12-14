cases_of <- function(group) lapply(setNames(fx_cases(group), fx_cases(group)), function(case) fx_load(group, case))

test_that("circmap matches MATLAB", expect_parity(cvp_circmap(), fx_load("circmap", "std")$map))
test_that("wrapped normal pdf and cdf match MATLAB", {
  for (case in fx_cases("wrappednormpdf")) {
    f <- fx_load("wrappednormpdf", case)
    expect_parity(cvp_wrappednormpdf(f$x, f$m, f$s, f$N), f$p, label = paste("pdf", case))
    g <- fx_load("wrappednormcdf", case)
    expect_parity(cvp_wrappednormcdf(g$x, g$m, g$s, g$N), g$p, label = paste("cdf", case))
  }
})
test_that("wrappednormestim matches MATLAB", {
  for (case in fx_cases("wrappednormestim")) {
    f <- fx_load("wrappednormestim", case)
    r <- cvp_wrappednormestim(f$angles, f$dim)
    expect_parity(r$m, as.vector(f$m), label = paste(case, "m"))
    expect_parity(r$s, as.vector(f$s), label = paste(case, "s"))
  }
})
test_that("wrappednormrnd matches MATLAB given the same uniform draws", {
  for (case in fx_cases("wrappednormrnd")) {
    f <- fx_load("wrappednormrnd", case)
    expect_parity(covarepr:::cvp_wrappednormrnd_raw(f$mu, f$sigma, f$n, f$pregen == 1, as.vector(f$u)), as.vector(f$r), label = case)
  }
  set.seed(3); a <- cvp_wrappednormrnd(0, 1, 5); set.seed(3); expect_identical(a, cvp_wrappednormrnd(0, 1, 5))
})
test_that("delay2spec matches MATLAB", {
  for (case in fx_cases("delay2spec")) {
    f <- fx_load("delay2spec", case)
    expect_parity(cvp_delay2spec(f$delay, f$dftlen), as.vector(f$y), label = case)
  }
})
test_that("spec2hspec matches MATLAB and errors on odd length", {
  for (case in fx_cases("spec2hspec")) {
    f <- fx_load("spec2hspec", case)
    if (f$fn == "error") expect_error(cvp_spec2hspec(as.vector(f$S)), "^spec2hspec: ") else expect_parity(cvp_spec2hspec(as.vector(f$S)), as.vector(f$y), label = case)
  }
})
test_that("replacezeros matches MATLAB given the same draws", {
  for (case in fx_cases("replacezeros")) {
    f <- fx_load("replacezeros", case)
    expect_parity(covarepr:::cvp_replacezeros_raw(as.vector(f$x), as.vector(f$u)), as.vector(f$y), label = case)
  }
})
test_that("spec_derivative matches MATLAB", {
  for (case in fx_cases("spec_derivative")) {
    f <- fx_load("spec_derivative", case)
    expect_parity(cvp_spec_derivative(f$dftlen, f$fs), as.vector(f$y), label = case)
  }
})
test_that("minimum-phase spectra match MATLAB", {
  for (case in fx_cases("spec2minphasespec")) {
    f <- fx_load("spec2minphasespec", case)
    r <- cvp_spec2minphasespec(as.vector(f$X))
    expect_parity(r$M, as.vector(f$M), label = paste(case, "M"))
    expect_parity(r$lM, as.vector(f$lM), label = paste(case, "lM"))
  }
  for (case in fx_cases("hspec2minphaseloghspec")) {
    f <- fx_load("hspec2minphaseloghspec", case)
    expect_parity(cvp_hspec2minphaseloghspec(as.vector(f$X)), as.vector(f$y), label = paste(case, "log"))
    g <- fx_load("hspec2minphasehspec", case)
    expect_parity(cvp_hspec2minphasehspec(as.vector(g$X)), as.vector(g$y), label = paste(case, "hspec"))
  }
})
