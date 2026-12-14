# Contract and edge tests for the envelope/ family (M3), using in-memory signals.
env_sins <- function(fs = 16000) {
  f <- seq(100, fs / 2 - 100, by = 100)
  rbind(f, exp(-f / 4000) * exp(1i * f / 700))
}

test_that("bandwidth2rootradius follows the analytic root radius", {
  bw <- c(0, 50, 100, 250.5)
  fs <- 16000
  expect_equal(cvp_bandwidth2rootradius(bw, fs), exp(-pi * bw / fs))
  expect_identical(cvp_bandwidth2rootradius(numeric(0), fs), numeric(0))
  contract_expect_error(cvp_bandwidth2rootradius("50", fs), "bandwidth2rootradius")
  contract_expect_error(cvp_bandwidth2rootradius(50, 0), "bandwidth2rootradius")
  contract_expect_error(cvp_bandwidth2rootradius(50, c(16000, 8000)), "bandwidth2rootradius")
})

test_that("env_interp and env_extrap_sins_dcny handle parameter combinations and errors", {
  fs <- 16000
  s <- env_sins(fs)
  for (method in c("linear", "nearest", "spline")) {
    r <- cvp_env_interp(s, fs, 256, 0, method)
    expect_identical(dim(r), c(129L, 1L))
    expect_true(all(is.finite(r)))
  }
  r2 <- cvp_env_interp(s, fs, 255, TRUE, "linear", -3)
  expect_identical(dim(r2), c(128L, 1L))
  expect_true(all(is.finite(r2)))

  contract_expect_error(cvp_env_interp(s[1, , drop = FALSE], fs, 256), "env_interp")
  contract_expect_error(cvp_env_interp(s, fs, 256, c(1, 0, 0)), "env_interp")
  contract_expect_error(cvp_env_interp(s, fs, 256, 0, "linear", "bad"), "env_interp")
  contract_expect_error(cvp_env_interp(s, fs, 256, 0, "nope"), "interp1")

  ex <- cvp_env_extrap_sins_dcny(s, fs, 1)
  expect_identical(nrow(ex), 2L)
  expect_true(all(diff(Re(ex[1, ])) >= 0))
  expect_equal(Re(ex[1, ncol(ex)]), fs / 2)
  contract_expect_error(cvp_env_extrap_sins_dcny(rbind(100, 1), fs), "env_extrap_sins_dcny")
  contract_expect_error(cvp_env_extrap_sins_dcny(s, fs, 0, 0), "env_extrap_sins_dcny")
})

test_that("FIH and weighted linear prediction return shaped finite results", {
  fs <- 16000
  seg <- contract_sine(fs, 0.05, 150)
  for (fun in list(cvp_env_fihr, cvp_env_fihrzp)) {
    r <- fun(seg, fs, 0, 10)
    expect_length(r$LP, 11L)
    expect_true(is.finite(r$Energy) && r$Energy > 0)
    r2 <- fun(seg, fs, 150, 10)
    expect_length(r2$LP, 11L)
    expect_true(all(is.finite(r2$LP)))
  }
  contract_expect_error(cvp_env_fihr(seg, fs, 150, 10.5), "env_fihr")
  expect_error(cvp_env_fihr(seg[1:5], fs, 150, 10))
  contract_expect_error(cvp_env_fihr("x", fs, 150, 10), "env_fihr")

  for (fun in list(cvp_env_wlp_ste, cvp_env_swlp_ste)) {
    r <- fun(seg, 4, m = 2, k = 1)
    expect_length(r$A, 5L)
    expect_length(r$w, length(seg) + 4L)
    expect_true(all(is.finite(r$A)) && all(is.finite(r$w)))
  }
  z <- cvp_env_xlp_avs(seg, 4, m = 2)
  expect_length(z$A, 5L)
  expect_identical(dim(z$Z), c(5L, length(seg) + 4L))

  contract_expect_error(cvp_env_wlp_ste(numeric(0), 4), "env_wlp_ste")
  contract_expect_error(cvp_env_wlp_ste(seg, 0), "env_wlp_ste")
  contract_expect_error(cvp_env_wlp_ste(seg, 4, m = 2, k = 0), "env_wlp_ste")
  contract_expect_error(cvp_env_swlp_ste(seg, 4, m = 0), "env_swlp_ste")
  contract_expect_error(cvp_env_xlp_avs(seg, 4, m = -1), "env_xlp_avs")
})

test_that("true envelope, DCE/DLI envelopes and env_dap produce finite envelopes", {
  fs <- 16000
  S <- matrix(stats::fft(contract_sine(fs, 512 / fs, 500)), nrow = 1)
  te <- cvp_env_te(S, 30)
  expect_identical(dim(te$E), c(1L, 257L))
  expect_true(is.matrix(te$cc))
  expect_true(is.finite(te$n))
  contract_expect_error(cvp_env_te(matrix(numeric(0), 0, 0), 30), "env_te")
  contract_expect_error(cvp_env_te(S, 30.5, mode = 0), "env_te")
  contract_expect_error(cvp_env_te(S[, 1:511, drop = FALSE], 30, mode = 513), "env_te")

  sins <- env_sins(fs)
  af <- list(list(sins = sins), list(sins = sins))
  sfa <- cvp_env_dce_sfa(af, fs, 10, TRUE)
  expect_named(sfa, c("cc", "E"))
  mfa <- cvp_env_dce_mfa(af, fs, 10, TRUE)
  expect_true(all(c("cc", "Dk", "E", "a") %in% names(mfa)))
  dli <- cvp_env_dli_mfa(af, fs, 512, TRUE)
  expect_length(dli, 257L)
  contract_expect_error(cvp_env_dce_sfa(list(1), fs, 10), "env_dce_sfa")
  contract_expect_error(cvp_env_dce_sfa(af, fs, 10, scale = "bark"), "env_dce_sfa")
  contract_expect_error(cvp_env_dce_mfa(list(), fs, 10), "env_dce_mfa")
  contract_expect_error(cvp_env_dli_mfa(list(), fs, 512), "env_dli_mfa")

  dap <- cvp_env_dap(sins, fs, 16, 512)
  expect_length(dap$g, 1L)
  expect_length(dap$a, 17L)
  expect_length(dap$E, 257L)
  contract_expect_error(cvp_env_dap(rbind(100, 1), fs, 4, 512), "env_dap")
  contract_expect_error(cvp_env_dap(sins, fs, 0, 512), "env_dap")
})

test_that("polystab2 and phase_rpspd enforce stability and shape contracts", {
  stable <- cvp_polystab2(c(1, -0.5, 0.06))
  expect_true(all(Mod(polyroot(rev(stable))) <= 1 + 1e-12))
  # A polynomial with roots outside the unit circle must be reflected inside.
  unstable <- cvp_polystab2(c(1, -3, 2.5, -0.6))
  expect_true(all(Mod(polyroot(rev(unstable))) <= 1 + 1e-12))
  contract_expect_error(cvp_polystab2(numeric(0)), "polystab2")
  contract_expect_error(cvp_polystab2(c(1, NaN)), "polystab2")

  fr <- list(list(t = 0.01, f0 = 120, sins = rbind(c(0, 200, 400), c(1, 1, 1), c(0, 0.5, 1))))
  set.seed(1); a <- cvp_phase_rpspd(fr, 16000)
  set.seed(1); b <- cvp_phase_rpspd(fr, 16000)
  expect_identical(a, b)
  expect_named(a, c("PE", "AE", "opt"))
  expect_identical(nrow(a$PE), 1L)
  contract_expect_error(cvp_phase_rpspd(list(), 16000), "phase_rpspd")
  contract_expect_error(cvp_phase_rpspd(fr, 16000, list(dftlen = 255)), "phase_rpspd")
})
