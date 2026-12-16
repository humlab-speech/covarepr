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

test_that("interp1ordered matches MATLAB", {
  for (case in fx_cases("interp1ordered")) {
    f <- fx_load("interp1ordered", case)
    expect_parity(cvp_interp1ordered(as.vector(f$x), as.vector(f$y), as.vector(f$xi), f$yid), as.vector(f$r), label = case)
  }
  expect_error(cvp_interp1ordered(1:3, 1:2, 1, 0), "^interp1ordered: ")
})
test_that("interp1td matches MATLAB", {
  for (case in fx_cases("interp1td")) {
    f <- fx_load("interp1td", case)
    r <- if (f$usefn == 1) cvp_interp1td(f$values, as.vector(f$t), log, exp) else cvp_interp1td(f$values, as.vector(f$t))
    expect_parity(as.vector(r), as.vector(f$r), label = case)
  }
  expect_error(cvp_interp1td(matrix(1, 2, 1), 1), "^interp1td: ")
})
test_that("interp1_fixnan matches MATLAB", {
  for (case in fx_cases("interp1_fixnan")) {
    f <- fx_load("interp1_fixnan", case)
    expect_parity(cvp_interp1_fixnan(as.vector(f$x), f$method), as.vector(f$r), label = case)
  }
  expect_identical(cvp_interp1_fixnan(c(NaN, 1, 2)), c(1, 1, 2))
  expect_error(cvp_interp1_fixnan(c(NaN, 1, NaN)), "^interp1_fixnan: ")
})
test_that("irregsampling2uniformsampling matches MATLAB", {
  for (case in fx_cases("irregsampling2uniformsampling")) {
    f <- fx_load("irregsampling2uniformsampling", case)
    r <- if (f$usefn == 1) cvp_irregsampling2uniformsampling(as.vector(f$T), f$X, as.vector(f$nT), log, exp, f$method, f$def)
         else cvp_irregsampling2uniformsampling(as.vector(f$T), f$X, as.vector(f$nT), method = f$method, def = f$def)
    expect_parity(r, f$r, label = case)
  }
})
test_that("harmscale2hertzscale matches MATLAB", {
  for (case in fx_cases("harmscale2hertzscale")) {
    f <- fx_load("harmscale2hertzscale", case)
    extrap <- switch(f$mode, none = NULL, extrap = "extrap", fill = f$fill)
    r <- cvp_harmscale2hertzscale(f$X, f$f0s, f$fs, f$dftlen, if (f$hasdc == 1) as.vector(f$dcval),
                                  if (f$usefn == 1) log, if (f$usefn == 1) exp, f$method, extrap)
    expect_parity(r$X, f$Xr, label = paste(case, "X"))
    expect_parity(r$F, as.vector(f$F), label = paste(case, "F"))
  }
})
test_that("gen_analysis_times matches MATLAB", {
  for (case in fx_cases("gen_analysis_times")) {
    f <- fx_load("gen_analysis_times", case)
    if (f$fn == "error") { expect_error(cvp_gen_analysis_times(numeric(8000), 8000, 0.05), "^gen_analysis_times: "); next }
    extra <- if (f$method == 0) list(f$step) else list(f$f0sin, f$nbperper)
    r <- do.call(cvp_gen_analysis_times, c(list(numeric(f$wavlen), f$fs, f$tmargin, f$usesampletimes == 1, f$method), extra))
    expect_parity(as.vector(r), as.vector(f$r), label = case)
  }
})
test_that("nearest_first is which.min(abs(k - t)) per target", {
  ref <- function(k, t) vapply(t, function(x) { w <- which.min(abs(k - x)); if (length(w)) w else NA_integer_ }, 0L)
  set.seed(5)
  for (i in 1:200) {
    k <- sort(round(runif(sample(1:30, 1), 0, 50) * 2) / 2)   # ties and repeated values
    t <- c(round(runif(20, -5, 55) * 2) / 2, k[1], k[length(k)])
    expect_identical(covarepr:::cvp_nearest_first_raw(k, t), ref(k, t))
    ku <- sample(k); ku[sample(length(ku), 1)] <- NaN            # unsorted, NaN: full scan
    expect_identical(covarepr:::cvp_nearest_first_raw(ku, t), ref(ku, t))
  }
  expect_identical(covarepr:::cvp_nearest_first_raw(c(NaN, NaN), 1), NA_integer_)
})
