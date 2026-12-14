# Contract and analytic edge tests for the sinusoidal/glottal family (M4).
sin_matrix <- function() {
  rbind(c(0, 200, 400, 600), c(1, 0.5, 0.25, 0.1), c(0, 0, 0, 0))
}

test_that("sin2shm and sin2sig enforce matrix contracts", {
  s <- sin_matrix()
  m <- cvp_sin2shm(s)
  expect_true(is.complex(m) && length(m) > 0 && all(is.finite(m)))
  contract_expect_error(cvp_sin2shm(s[1:2, , drop = FALSE]), "sin2shm")
  contract_expect_error(cvp_sin2shm(s, list(dc_extrap = 2)), "sin2shm")
  contract_expect_error(cvp_sin2shm(rbind(c(0, 200), c(1, 1), c(0, 0))), "sin2shm")

  q <- cvp_sin2sig(s, 16000, 32)
  expect_named(q, c("s", "t"))
  expect_length(q$s, 32L)
  expect_length(q$t, 32L)
  expect_true(all(is.finite(q$s)) && all(is.finite(q$t)))
  contract_expect_error(cvp_sin2sig(s, 16000, 32, deriv = 1), "sin2sig")
  contract_expect_error(cvp_sin2sig(s, 16000, 0), "sin2sig")
  contract_expect_error(cvp_sin2sig(s[1:2, , drop = FALSE], 16000, 32), "sin2sig")
})

test_that("window and spectral helpers accept valid inputs and reject malformed parameters", {
  fs <- 16000
  expect_length(cvp_interp1_extrapbounds(c(1, 2, 3, 4)), 4L)
  expect_equal(cvp_mainlobebw(rep(1, 32), fs), 1000, tolerance = 1e-6)
  contract_expect_error(cvp_mainlobebw("x", fs), "mainlobebw")

  f0s <- matrix(c(0.02, 0.05, 0.08, 120, 125, 130), ncol = 2)
  expect_true(is.finite(cvp_get_optimal_winlen(f0s, fs, 2, list(win_durnbper = 4))))
  contract_expect_error(cvp_get_optimal_winlen(f0s, fs, 2, list()), "get_optimal_winlen")
  contract_expect_error(cvp_get_optimal_winlen(f0s, fs, 0, list(win_durnbper = 4)), "get_optimal_winlen")
  contract_expect_error(cvp_get_optimal_winlen("x", fs, 1, list(win_durnbper = 4)), "get_optimal_winlen")

  w <- contract_sine(fs, 0.1, 200)
  S <- stats::fft(w)
  fit <- cvp_spec_fit_freq_amp(S, fs, 10)
  expect_true(all(c("freq", "amp", "p") %in% names(fit)))
  expect_true(is.finite(fit$freq) && is.finite(fit$amp))
  expect_length(fit$p, 3L)
  contract_expect_error(cvp_spec_fit_freq_amp(S, fs, 10.5), "spec_fit_freq_amp")
  contract_expect_error(cvp_spec_fit_freq_amp(S, fs, 10, 2), "spec_fit_freq_amp")

  si <- cvp_spec_getsins(S, fs)
  expect_identical(nrow(si), 5L)
  expect_true(all(is.finite(si)))
  sf <- cvp_spec_getsins_f0(S, fs, 200)
  expect_identical(nrow(sf), 5L)
  contract_expect_error(cvp_spec_getsins(complex(0, length = 7), fs), "spec_getsins")
  contract_expect_error(cvp_spec_getsins_f0(S, fs, 0), "spec_getsins_f0")
  contract_expect_error(cvp_spec_getsins_f0(S, fs, 200, max_h = -1), "spec_getsins_f0")
})

test_that("rd_msp, sin_analysis, synthesis and ahm_air_analysis2 have shape and error contracts", {
  fs <- 16000
  w <- contract_sine(fs, 0.1, 200)
  f0s <- matrix(c(0.02, 0.05, 0.08, 120, 125, 130), ncol = 2)
  a <- cvp_sin_analysis(w, fs, f0s, list(frames_keepspec = TRUE))
  expect_named(a, c("frames", "syn", "opt"))
  expect_true(length(a$frames) >= 1L)
  dst <- cvp_rd_msp(a$frames, fs)
  expect_true(is.matrix(dst) && ncol(dst) == 3)
  expect_true(all(is.finite(dst)))
  contract_expect_error(cvp_rd_msp(list(), fs), "rd_msp")
  contract_expect_error(cvp_rd_msp(a$frames, fs, list(search_method = 3)), "rd_msp")

  so <- cvp_sin_synthesis_ola(a$frames, length(w), fs)
  expect_length(so$syn, length(w))
  expect_true(all(is.finite(so$syn)))
  contract_expect_error(cvp_sin_synthesis_ola(list(1), length(w), fs), "sin_synthesis_ola")

  hm <- cvp_hm_synthesis4(a$frames, length(w), fs)
  expect_length(hm$syn, length(w))
  contract_expect_error(cvp_hm_synthesis4(list(), length(w), fs), "hm_synthesis4")

  contract_expect_error(cvp_sin_analysis(w, fs, "bad"), "sin_analysis")
  contract_expect_error(cvp_sin_analysis(w, fs, cbind(c(0.02, 0.05), c(120, 0)), list(fharmonic = TRUE)), "sin_analysis")
  contract_expect_error(cvp_sin_analysis(w, fs, f0s, list(fadapted = TRUE, use_ls = FALSE)), "sin_analysis")
  contract_expect_error(cvp_sin_analysis(w, fs, f0s, list(fadapted = TRUE, fquasiharm = TRUE)), "sin_analysis")

  wav <- contract_sine(fs, 0.12, 200)
  f0in <- matrix(c(0.02, 0.04, 0.06, 0.08, 120, 120, 120, 120), ncol = 2)
  air <- cvp_ahm_air_analysis2(wav, fs, f0in, list(do_final_ahm_step = FALSE, debug = 0))
  expect_named(air, c("f0sout", "frames", "opt"))
  expect_true(length(air$frames) >= 1L)
  contract_expect_error(cvp_ahm_air_analysis2(wav, fs, "bad"), "ahm_air_analysis2")
  contract_expect_error(cvp_ahm_air_analysis2(wav, fs, matrix(c(0.02, 0.04, 0, 0), ncol = 2)), "ahm_air_analysis2")
})
