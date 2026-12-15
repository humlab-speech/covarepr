# Analytic and edge properties for the sinusoidal and glottal-model family (M4).

test_that("Rd2tetpta and gfm_spec_lf obey the LF model relations", {
  fs <- 16000
  rd <- c(0.3, 0.5, 1, 2, 4)
  par <- cvp_Rd2tetpta(rd)
  expect_named(par, c("te", "tp", "ta"))
  expect_true(all(vapply(par, function(x) length(x) == length(rd) && all(is.finite(x) & x > 0), TRUE)))
  expect_true(all(diff(par$ta) > 0))
  f <- seq(100, 7900, by = 100)
  p1 <- cvp_Rd2tetpta(1)
  g1 <- cvp_gfm_spec_lf(f, fs, 1 / 120, 1, p1$te, p1$tp, p1$ta)
  g2 <- cvp_gfm_spec_lf(f, fs, 1 / 120, 2, p1$te, p1$tp, p1$ta)
  expect_length(g1, length(f))
  expect_true(all(is.finite(g1)))
  expect_lt(max(Mod(g2 - 2 * g1)), 1e-12)
  expect_error(cvp_gfm_spec_lf("x", fs, 0.01, 1, 0.4, 0.5, 0.01), "^gfm_spec_lf: f")
})

test_that("sin2shm builds a conjugate-symmetric spectrum and options trim harmonics", {
  sins <- rbind(c(0, 200, 400, 600), c(1, 0.5, 0.25, 0.1), c(0, 0.2, -0.5, 1.0))
  m <- cvp_sin2shm(sins)
  expect_type(m, "complex")
  expect_length(m, 6L)
  expect_equal(Im(m[1]), 0, tolerance = 0)
  expect_lt(max(Mod(m[length(m):2] - Conj(m[2:length(m)]))), 1e-12)
  expect_equal(Mod(m[2]), sins[2, 2], tolerance = 1e-12)
  expect_equal(Mod(m[3]), sins[2, 3], tolerance = 1e-12)
  m1 <- cvp_sin2shm(sins, list(dc_extrap = 1))
  expect_equal(Mod(m1[1]), Mod(m1[2]), tolerance = 1e-12)
  expect_equal(Mod(cvp_sin2shm(sins, list(dc_extrap = 0))[1]), sins[2, 1], tolerance = 1e-12)
  expect_length(cvp_sin2shm(sins, list(nbh = 2)), 4L)
  expect_length(cvp_sin2shm(sins, list(prevpow2 = TRUE)), 4L)
  expect_length(cvp_sin2shm(sins, list(max_freq = 500)), 4L)
})

test_that("sin2sig is centred and harmonic amplitude scales linearly", {
  fs <- 16000
  sins <- rbind(c(0, 200, 400), c(1, 0.5, 0.25), c(0, 0, 0))
  q1 <- cvp_sin2sig(sins, fs, 65)
  expect_equal(q1$t[1], -q1$t[65], tolerance = 1e-12)
  expect_equal(diff(q1$t), rep(1 / fs, 64), tolerance = 1e-12)
  q2 <- cvp_sin2sig(rbind(sins[1, ], 2 * sins[2, ], sins[3, ]), fs, 65)
  expect_equal(q2$s, 2 * q1$s, tolerance = 1e-12)
})

test_that("spectral peak picks and Rd tracking behave on a two-tone frame", {
  fs <- 16000
  n <- 512
  tt <- (0:(n - 1)) / fs
  x <- 0.5 * cos(2 * pi * 200 * tt) + 0.25 * cos(2 * pi * 400 * tt + 0.5)
  S <- stats::fft(x)
  idx <- which.max(Mod(S[1:(n / 2 + 1)]))
  fit <- cvp_spec_fit_freq_amp(S, fs, idx)
  expect_true(all(c("freq", "amp", "p") %in% names(fit)))
  expect_lt(abs(fit$freq - 200), 10)
  expect_gt(fit$amp, 0)
  expect_length(fit$p, 3L)
  expect_null(cvp_spec_fit_freq_amp(S, fs, 1)$p)

  si <- cvp_spec_getsins(S, fs)
  expect_identical(nrow(si), 5L)
  expect_equal(si[1, 1], 0, tolerance = 0)
  f <- si[1, ]
  j <- which.min(abs(f - 200))
  expect_lt(abs(f[j] - 200), 10)
  expect_equal(si[5, j], 1, tolerance = 0)
  k <- which.min(abs(f - 400))
  expect_lt(abs(f[k] - 400), 10)
  expect_equal(si[5, k], 1, tolerance = 0)

  sf <- cvp_spec_getsins_f0(S, fs, 200)
  expect_identical(dim(sf), c(5L, 41L))
  expect_equal(sf[4, ], 0:40, tolerance = 0)
  expect_equal(sf[1, 1], 0, tolerance = 0)
  expect_lt(abs(sf[1, 2] - 200), 10)
  expect_lt(abs(sf[1, 3] - 400), 10)
  expect_identical(dim(cvp_spec_getsins_f0(S, fs, 200, max_h = 2)), c(5L, 3L))

  frames <- list(list(t = 0.05, f0 = 120,
                      sins = rbind(c(0, 120, 240, 360), c(0, 1, 1, 1), rep(0, 4))))
  expect_warning(rd <- cvp_rd_msp(frames, fs), "order of the harmonic model is too low")
  expect_identical(dim(rd), c(1L, 3L))
  expect_equal(rd[1, 1], 0.05, tolerance = 0)
  expect_true(all(is.finite(rd)))
  expect_true(rd[1, 3] >= 0 && rd[1, 3] <= 1)

  w <- contract_sine(fs, 0.1, 200)
  f0s <- matrix(c(0.02, 0.05, 0.08, rep(200, 3)), ncol = 2)
  a <- cvp_sin_analysis(w, fs, f0s, list(use_ls = FALSE, fquasiharm = TRUE))
  rd2 <- cvp_rd_msp(a$frames, fs)
  expect_identical(nrow(rd2), length(a$frames))
  expect_equal(rd2[, 1], vapply(a$frames, function(fr) fr$t, 0), tolerance = 1e-12)
  expect_true(all(is.finite(rd2)))
})

test_that("sin_analysis and both synthesizers reconstruct a synthetic vowel", {
  fs <- 16000
  w <- contract_vowel(fs, 0.2, 120)
  f0s <- matrix(c(seq(0.02, 0.18, by = 0.01), rep(120, 17)), ncol = 2)
  a <- cvp_sin_analysis(w, fs, f0s, list(fuse = FALSE, frames_keepspec = TRUE))
  expect_named(a, c("frames", "syn", "opt"))
  expect_length(a$frames, nrow(f0s))
  expect_true(all(vapply(a$frames, function(fr) {
    all(c("t", "f0", "winlen", "dftlen", "RCN", "sins") %in% names(fr))
  }, TRUE)))
  expect_true(all(vapply(a$frames, function(fr) nrow(fr$sins) >= 3L && ncol(fr$sins) >= 1L, TRUE)))
  so <- cvp_sin_synthesis_ola(a$frames, length(w), fs)
  hm <- cvp_hm_synthesis4(a$frames, length(w), fs)
  expect_length(so$syn, length(w))
  expect_length(hm$syn, length(w))
  expect_true(all(is.finite(so$syn)) && all(is.finite(hm$syn)))
  expect_gt(stats::cor(so$syn, w), 0.9)
  expect_gt(stats::cor(hm$syn, w), 0.8)

  expect_length(cvp_sin_analysis(w, fs, f0s, list(win_fn = function(n) rep(1, n)))$frames, 17L)
  expect_length(cvp_sin_analysis(w, fs, f0s, list(normstr = ""))$frames, 17L)
  expect_length(cvp_sin_analysis(w, fs, f0s, list(normstr = NULL))$frames, 17L)
  expect_error(cvp_sin_analysis(w, fs, f0s, list(win_fn = "bad")), "^sin_analysis: win_fn")
  spec_fr <- cvp_sin_analysis(w, fs, f0s, list(fuse = FALSE, use_ls = FALSE,
                                               frames_keepspec = TRUE))$frames
  expect_true(all(vapply(spec_fr, function(fr) "S" %in% names(fr), TRUE)))
  expect_length(cvp_sin_analysis(w, fs, f0s, list(win_dropoutside = FALSE))$frames, 17L)
  rs <- cvp_sin_analysis(w, fs, f0s, list(resyn = TRUE))
  expect_length(rs$syn, length(w))
  expect_true(all(is.finite(rs$frames[[1]]$SNR)))
  expect_length(cvp_sin_analysis(w, fs, f0s, list(fharmonic = FALSE, use_ls = FALSE))$frames, 17L)
  expect_length(cvp_sin_analysis(w, fs, f0s, list(fquasiharm = TRUE, use_ls = FALSE))$frames, 17L)
  expect_length(cvp_sin_analysis(w, fs, f0s, list(fharmonic = FALSE, use_ls = TRUE))$frames, 17L)

  t1 <- matrix(f0s[, 1], ncol = 1)
  expect_error(cvp_sin_analysis(w, fs, t1, list(fharmonic = TRUE, use_ls = FALSE)),
               "^sin_analysis: an input f0 curve")
  expect_error(cvp_sin_analysis(w, fs, t1, list(fadapted = TRUE)),
               "^sin_analysis: an input f0 curve")
  expect_length(cvp_sin_analysis(w, fs, t1, list(win_durf0sync = FALSE,
                                                 fharmonic = FALSE, use_ls = FALSE))$frames, 17L)
  expect_error(cvp_sin_analysis(w, fs, matrix(c(0, 0.001), ncol = 1),
                                list(win_durf0sync = FALSE, fharmonic = FALSE, use_ls = FALSE)),
               "^sin_analysis: all windows lie outside")
  expect_error(cvp_sin_synthesis_ola(a$frames, 1, fs),
               "^sin_synthesis_ola: part of the frame is out of the signal")
  expect_error(cvp_hm_synthesis4(a$frames, 1, fs), "^hm_synthesis4: wavlen must be at least 2")
  emptyfr <- list(list(t = 0.01, f0 = 120, sins = matrix(numeric(0), 3, 0)),
                  list(t = 0.02, f0 = 120, sins = matrix(numeric(0), 3, 0)))
  expect_error(cvp_hm_synthesis4(emptyfr, 1000, fs),
               "^hm_synthesis4: every frame needs a DC")
})

test_that("window selection and AHM analysis obey scaling and contract rules", {
  fs <- 16000
  expect_lt(abs(cvp_mainlobebw(rep(1, 32), fs) - 2 * fs / 32), 1e-3)
  expect_lt(abs(cvp_mainlobebw(rep(1, 64), fs) - cvp_mainlobebw(rep(1, 32), fs) / 2), 1e-3)
  expect_lt(abs(cvp_mainlobebw(rep(1, 32), 2 * fs) - 2 * cvp_mainlobebw(rep(1, 32), fs)), 1e-3)
  hann <- 0.5 * (1 - cos(2 * pi * (0:63) / 63))
  expect_gt(cvp_mainlobebw(hann, fs), cvp_mainlobebw(rep(1, 64), fs))
  expect_error(cvp_mainlobebw("x", fs), "^mainlobebw: ")

  f1 <- matrix(c(0.02, 0.05, 120, 120), ncol = 2)
  f2 <- matrix(c(0.02, 0.05, 240, 240), ncol = 2)
  w1 <- cvp_get_optimal_winlen(f1, fs, 1, list(win_durnbper = 4))
  w2 <- cvp_get_optimal_winlen(f2, fs, 1, list(win_durnbper = 4))
  expect_equal(w1 %% 2, 1)
  expect_true(w1 > 0)
  expect_gt(w1 / w2, 1.8)
  expect_lt(w1 / w2, 2.2)
  expect_error(cvp_get_optimal_winlen(f1, fs, 3, list(win_durnbper = 4)),
               "^get_optimal_winlen: ")
  expect_error(cvp_get_optimal_winlen(f1, fs, 1, list()), "^get_optimal_winlen: opt needs")

  wav <- contract_sine(fs, 0.2, 200)
  f0in <- matrix(c(seq(0.02, 0.18, by = 0.02), rep(200, 9)), ncol = 2)
  a <- cvp_ahm_air_analysis2(wav, fs, f0in, list(do_final_ahm_step = FALSE, debug = 0))
  expect_named(a, c("f0sout", "frames", "opt"))
  expect_identical(ncol(a$f0sout), 2L)
  expect_true(all(is.finite(a$f0sout)))
  expect_true(all(abs(a$f0sout[, 2] - 200) < 20))
  expect_true(length(a$frames) >= 2L)
  expect_error(cvp_ahm_air_analysis2(wav, fs, matrix(c(0.02, 0.04, 0, 0), ncol = 2)),
               "^ahm_air_analysis2: the fundamental")
  expect_error(cvp_ahm_air_analysis2(wav, fs,
                                      matrix(c(0.02, 0.04, 0.06, 5000, 5000, 5000), ncol = 2)),
               "^ahm_air_analysis2: the window lengths")
  expect_error(cvp_ahm_air_analysis2(numeric(100), fs,
                                      matrix(c(0, 0.1, 100, 100), 2, byrow = TRUE)),
               "^ahm_air_analysis2: fewer than two")
})
