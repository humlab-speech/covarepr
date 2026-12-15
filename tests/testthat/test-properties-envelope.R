# Analytic and edge properties for the envelope family (M3).

test_that("weighted linear prediction recovers a stationary AR(2) process", {
  set.seed(1)
  n <- 2000
  e <- stats::rnorm(n)
  x <- numeric(n)
  for (i in 3:n) x[i] <- 0.5 * x[i - 1] - 0.25 * x[i - 2] + e[i]
  wlp <- cvp_env_wlp_ste(x, 2, m = 2, k = 1)
  swlp <- cvp_env_swlp_ste(x, 2, m = 2, k = 1)
  xlp <- cvp_env_xlp_avs(x, 2)
  expect_length(wlp$A, 3L)
  expect_length(wlp$w, length(x) + 2L)
  expect_lt(max(abs(wlp$A - c(1, -0.5, 0.25))), 0.1)
  expect_lt(max(abs(swlp$A - c(1, -0.5, 0.25))), 0.15)
  expect_length(xlp$A, 3L)
  expect_identical(dim(xlp$Z), c(3L, length(x) + 2L))
  expect_true(all(is.finite(xlp$A)) && all(is.finite(xlp$Z)))
})

test_that("true envelope is flat for a flat spectrum and transposes one-column input", {
  fs <- 16000
  w <- contract_sine(fs, 0.1, 500)
  S <- matrix(stats::fft(w), nrow = 1)
  te <- cvp_env_te(S, 30, mode = 0)
  expect_named(te, c("E", "cc", "n"))
  expect_identical(dim(te$E), c(1L, as.integer(ncol(S) / 2 + 1L)))
  expect_true(all(is.finite(te$E)))
  flat <- matrix(rep(1 + 0i, 64), nrow = 1)
  tf <- cvp_env_te(flat, 8, mode = 0)
  expect_equal(as.vector(Mod(tf$E)), rep(1, 33), tolerance = 1e-8)
  expect_equal(cvp_env_te(matrix(S, ncol = 1), 30, mode = 0)$E, te$E, tolerance = 1e-12)
  Sc <- matrix(stats::fft(w) * exp(1i * 0.3), nrow = 1)
  expect_true(all(is.finite(cvp_env_te(Sc, 20, mode = 0)$E)))
  expect_true(all(is.finite(cvp_env_te(S, 20, gamma = 2)$E)))
  expect_error(cvp_env_te(S, 0), "^env_te: order")
})

test_that("envelope interpolation, extrapolation and cepstral envelopes obey contracts", {
  fs <- 16000
  s <- rbind(seq(100, 7900, 400), exp(-seq(100, 7900, 400) / 4000))
  r <- cvp_env_interp(s, fs, 256, TRUE, "linear")
  expect_identical(dim(r), c(129L, 1L))
  expect_error(cvp_env_interp(rbind(c(1000, 800, 600, 400, 200, 100), rep(1, 6)),
                              fs, 256, TRUE, "linear"),
               "not increasing in frequency")
  dense <- rbind(c(7999, 7999.001, 7999.002, 7999.003, 7999.004, 7999.9999), rep(1, 6))
  expect_warning(cvp_env_interp(dense, fs, 256, TRUE, "linear"),
                 "median frequency difference")
  expect_error(cvp_env_interp(rbind(c(100, 200, 300), rep(1, 3)), fs, 256, 0),
               "need at least six components")

  ex1 <- cvp_env_extrap_sins_dcny(s, fs, 1)
  expect_identical(nrow(ex1), 2L)
  expect_equal(Re(ex1[1, 1]), 100, tolerance = 0)
  expect_equal(Re(ex1[1, ncol(ex1)]), fs / 2, tolerance = 0)
  expect_equal(ex1[2, ncol(ex1)], s[2, ncol(s)], tolerance = 0)
  expect_identical(dim(cvp_env_extrap_sins_dcny(s, fs, 2)), dim(s)[1:2])
  expect_error(cvp_env_extrap_sins_dcny(s, fs, 0, 0), "^env_extrap_sins_dcny: mf0")

  expect_error(cvp_env_fihrzp(numeric(2049), fs, 150, 10),
               "^env_fihrzp: Seg must be at most 2048")
  expect_error(cvp_env_fihrzp(numeric(0), fs, 150, 10), "^env_fihrzp: Seg is too short")

  sa <- cvp_sin_analysis(contract_sine(fs, 0.1, 200), fs,
                         matrix(c(0.02, 0.05, 0.08, 200, 200, 200), ncol = 2),
                         list(fuse = FALSE))
  sfa <- cvp_env_dce_sfa(sa$frames[[1]], fs, order = 4)
  expect_named(sfa, c("cc", "E"))
  expect_length(sfa$cc, 5L)
  expect_length(sfa$E, 2049L)
  expect_true(all(is.finite(sfa$E)))
  mfa <- cvp_env_dce_mfa(sa$frames, fs, order = 4)
  expect_named(mfa, c("cc", "Dk", "E", "a"))
  expect_length(mfa$cc, 5L)
  expect_length(mfa$E, 2049L)
  expect_length(mfa$a, length(sa$frames))
  dli <- cvp_env_dli_mfa(sa$frames, fs, 256)
  expect_length(dli, 129L)
  expect_true(all(is.finite(dli)))
  expect_error(cvp_env_dce_sfa(sa$frames[[1]], fs, 0), "^env_dce_sfa: need order")
  expect_error(cvp_env_dce_sfa(sa$frames[[1]], fs, 4, Bw = -1), "^env_dce_sfa: need order")
  expect_error(cvp_env_dce_sfa(list(), fs, 4), "^env_dce_sfa: af must be")
  expect_error(cvp_env_dce_sfa(list(1), fs, 4), "^env_dce_sfa: af must be")
  expect_error(cvp_env_dli_mfa(sa$frames, fs, 255), "^env_dli_mfa: dftlen must be even")

  cfr <- list(list(t = 0.01, f0 = 120,
                   sins = rbind(c(0, 200, 400, 600),
                                c(1, 1, 1, 1) * exp(1i * 0.5), rep(0, 4))))
  csfa <- cvp_env_dce_sfa(cfr, fs, 4, extrap_dcny = FALSE)
  expect_true(is.complex(csfa$E) && all(is.finite(csfa$E)))

  sins <- rbind(seq(100, 7000, by = 300), exp(-seq(100, 7000, by = 300) / 3000), rep(0, 24))
  dap <- cvp_env_dap(sins, fs, 4, 512)
  expect_named(dap, c("g", "a", "E"))
  expect_length(dap$E, 257L)
  expect_true(all(is.finite(dap$E)))
  expect_true(suppressWarnings(all(is.finite(cvp_env_dap(sins, fs, 4, 512, list(minbw = 100))$E))))

  b <- cvp_polystab2(c(1, -0.5))
  expect_length(b, 2L)
  expect_true(all(Mod(polyroot(rev(as.vector(b)))) <= 1 + 1e-12))

  fr <- list(list(t = 0.01, f0 = 120, sins = rbind(c(0, 200, 400), c(1, 1, 1), c(0, 0, 0))))
  expect_error(cvp_phase_rpspd(fr, fs, list(pd_method = 5)), "^phase_rpspd: pd_method")
})
