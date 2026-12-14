test_that("bandwidth2rootradius matches MATLAB", {
  f <- fx_load("bandwidth2rootradius", "std")
  expect_parity(cvp_bandwidth2rootradius(as.vector(f$bw), f$fs), as.vector(f$r))
  expect_error(cvp_bandwidth2rootradius("a", 1), "^bandwidth2rootradius: ")
})
test_that("env_interp matches MATLAB", {
  for (case in fx_cases("env_interp")) {
    f <- fx_load("env_interp", case)
    extrap <- switch(f$mode, none = NULL, extrap = "extrap", fill = f$fill)
    r <- cvp_env_interp(f$sins, f$fs, f$dftlen, as.vector(f$extrap_dcny), f$method, extrap)
    expect_parity(r, f$E, label = case)
  }
  expect_error(cvp_env_interp(matrix(1:6, 2), 16000, 64), "^env_interp: ")
})
test_that("env_extrap_sins_dcny matches MATLAB", {
  for (case in fx_cases("env_extrap_sins_dcny")) {
    f <- fx_load("env_extrap_sins_dcny", case)
    r <- cvp_env_extrap_sins_dcny(f$sins, f$fs, f$method, if (f$mf0 > 0) f$mf0)
    expect_parity(r, f$r, label = case)
  }
})
test_that("env_fihr and env_fihrzp match MATLAB", {
  for (g in c("env_fihr", "env_fihrzp")) for (case in fx_cases(g)) {
    f <- fx_load(g, case)
    r <- (if (g == "env_fihr") cvp_env_fihr else cvp_env_fihrzp)(as.vector(f$seg), f$fs, f$f0, f$order)
    expect_bound(r$LP, as.vector(f$LP), paste0(g, "_lp"), case)
    expect_parity(r$Energy, as.vector(f$E), label = paste(g, case, "E"))
  }
})

test_that("weighted linear prediction matches MATLAB", {
  for (g in c("env_wlp_ste", "env_swlp_ste")) for (case in fx_cases(g)) {
    f <- fx_load(g, case)
    fun <- get(paste0("cvp_", g))
    m <- if (f$m > 0) f$m
    if (f$fn == "error") { expect_error(fun(as.vector(f$s), f$p, m, f$k), paste0("^", g, ": ")); next }
    r <- fun(as.vector(f$s), f$p, m, f$k)
    expect_bound(r$A, as.vector(f$A), paste0(g, "_a"), case)
    expect_parity(r$w, as.vector(f$w), label = paste(g, case, "w"))
  }
  set.seed(1); r <- cvp_env_wlp_ste(numeric(50), 4); expect_true(all(is.finite(r$A)))
})
test_that("env_xlp_avs matches MATLAB", {
  for (case in fx_cases("env_xlp_avs")) {
    f <- fx_load("env_xlp_avs", case)
    r <- cvp_env_xlp_avs(as.vector(f$s), f$p, if (f$m > 0) f$m)
    expect_parity(r$A, as.vector(f$A), label = paste(case, "A"))
    expect_parity(r$Z, f$Z, label = paste(case, "Z"))
  }
})

test_that("env_te matches MATLAB", {
  for (case in fx_cases("env_te")) {
    f <- fx_load("env_te", case)
    gamma <- if (f$hasgamma == 1) f$gamma
    if (f$fn == "error") { expect_error(cvp_env_te(f$S, f$order, f$mode, f$maxit, f$prec, f$pf, gamma), "^env_te: ", label = case); next }
    r <- cvp_env_te(f$S, f$order, f$mode, f$maxit, f$prec, f$pf, gamma)
    expect_parity(r$E, f$E, label = paste(case, "E"))
    expect_identical(r$n, as.vector(f$n), label = paste(case, "n"))
    expect_parity(r$cc, f$cc, label = paste(case, "cc"))
  }
})
