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
