# Analytic, metamorphic and edge properties for the formant, cepstral,
# spectral, wrapped-normal and interpolation families (M2 and M3).

test_that("formant tracking follows frame parameters and amplitude scaling", {
  fs <- 16000
  v <- contract_vowel(fs, 0.4, 120)
  r <- cvp_formant_cgdzp(v, fs)
  expect_named(r, c("formantPeaks", "t_analysis"))
  expect_identical(ncol(r$formantPeaks), 5L)
  expect_identical(nrow(r$formantPeaks), length(r$t_analysis))
  expect_true(all(is.finite(r$t_analysis)))
  expect_equal(diff(r$t_analysis), rep(0.01, length(r$t_analysis) - 1), tolerance = 1e-12)
  r5 <- cvp_formant_cgdzp(v, fs, 30, 5)
  expect_equal(diff(r5$t_analysis), rep(0.005, length(r5$t_analysis) - 1), tolerance = 1e-12)
  expect_true(nrow(r5$formantPeaks) > nrow(r$formantPeaks))
  expect_equal(r$formantPeaks, cvp_formant_cgdzp(5 * v, fs)$formantPeaks, tolerance = 1e-12)
  short <- cvp_formant_cgdzp(v[1:100], fs)
  expect_length(short$formantPeaks, 0L)
  expect_length(short$t_analysis, 0L)
  expect_error(cvp_formant_cgdzp(v, fs, frameShift = 0), "frame size and shift")
})

test_that("get_vowel_space geometry responds to mode and gender and validates inputs", {
  set.seed(1)
  X <- rbind(
    matrix(c(600, 1200), 500, 2, byrow = TRUE) + matrix(stats::rnorm(1000, 0, 40), 500),
    matrix(c(300, 2300), 500, 2, byrow = TRUE) + matrix(stats::rnorm(1000, 0, 40), 500),
    matrix(c(800, 1500), 500, 2, byrow = TRUE) + matrix(stats::rnorm(1000, 0, 40), 500))
  tri <- suppressWarnings(cvp_get_vowel_space(X, 1, "triangle"))
  poly <- suppressWarnings(cvp_get_vowel_space(X, 1, "polygon"))
  expect_named(tri, c("ratio", "centroids"))
  expect_true(is.finite(tri$ratio) && tri$ratio > 0)
  expect_identical(dim(tri$centroids), c(12L, 2L))
  expect_true(is.finite(poly$ratio) && poly$ratio > 0)
  expect_false(isTRUE(all.equal(tri$ratio, poly$ratio)))
  ratios <- vapply(0:2, function(g) suppressWarnings(cvp_get_vowel_space(X, g)$ratio), 0)
  expect_true(all(is.finite(ratios) & ratios > 0))
  expect_false(isTRUE(all.equal(ratios[1], ratios[2])))
  r <- suppressWarnings(cvp_get_vowel_space(X, 1, mode = "bad", scaling = TRUE))
  expect_identical(names(r), c("ratio", "centroids"))
  expect_error(cvp_get_vowel_space(X, 1, mode = "bad"), "mode must be")
})

test_that("cepstral, group-delay and voiced-frequency outputs keep their shapes", {
  fs <- 16000
  v <- contract_vowel(fs, 0.3, 120)
  gci <- seq(0.02, 0.28, by = 1 / 120)
  gs <- cvp_complex_cepstrum(v, fs, gci, rep(120, length(gci)), rep(1, length(gci)))
  expect_length(gs, length(v))
  expect_true(all(is.finite(gs)))
  silent <- cvp_complex_cepstrum(v, fs, gci, rep(120, length(gci)), rep(0, length(gci)))
  expect_true(all(silent == 0))
  expect_error(cvp_complex_cepstrum(v, fs, c(0.02, 9), c(120, 120), c(1, 1)), "gci outside the signal")

  mgd <- cvp_modified_group_delay_feature(v, fs)
  expect_named(mgd, c("grp_phase", "cep", "ts"))
  expect_identical(ncol(mgd$grp_phase), nrow(mgd$cep))
  expect_identical(nrow(mgd$cep), length(mgd$ts))
  expect_true(all(is.finite(mgd$cep)))
  mgd2 <- cvp_modified_group_delay_feature(v, fs, frame_shift = 0.02)
  expect_true(nrow(mgd2$cep) < nrow(mgd$cep))

  tm <- seq(0.03, 0.27, by = 0.02)
  mvf <- cvp_maximum_voiced_frequency(v, fs, rep(120, length(tm)), tm)
  expect_named(mvf, c("AS_IHPC", "AS_IHPC_ICPC", "AS", "IHPC", "ICPC"))
  expect_true(all(vapply(mvf, function(x) length(x) == length(tm) && all(is.finite(x)), TRUE)))
})

test_that("FChT locates a tone and gba2hspec matches the ARMA response", {
  fs <- 16000
  w <- contract_sine(fs, 0.1, 500)
  N <- 2048
  X <- cvp_fcht(w, 0, N)
  expect_length(X, N)
  expect_true(all(is.finite(X)))
  peak <- which.max(Mod(X[1:(N / 2 + 1)])) - 1
  expect_lt(abs(peak * fs / N - 500), 20)
  expect_warning(cvp_fcht(w, 1, N), "focal point")
  expect_error(cvp_fcht(w, 0, 100), "^fcht: ")

  win <- 0.5 - 0.5 * cos(2 * pi * (0:64) / 64)
  fg <- cvp_fchtgram(w, win, 32, 1024, fs, cbind(c(0.02, 0.04, 0.06), rep(500, 3)))
  expect_named(fg, c("X", "F", "T", "as"))
  expect_identical(dim(fg$X), c(513L, length(fg$T)))
  expect_length(fg$F, 513L)
  expect_false(is.unsorted(fg$T, strictly = TRUE))
  expect_true(all(abs(fg$as) <= 2 / length(win)))
  expect_error(cvp_fchtgram(w, win, 32, 1024, fs, "x"), "^fchtgram: ")
  expect_warning(cvp_fchtgram(w, win, 32, 1024, fs, cbind(c(0.02, 0.03), c(500, 5000))),
                 "focal point")

  g <- cvp_gba2hspec(1, c(1, 0.2), c(1, -0.5), 16)
  omega <- 2 * pi * (0:8) / 16
  expected <- (1 + 0.2 * exp(-1i * omega)) / (1 - 0.5 * exp(-1i * omega))
  expect_lt(max(Mod(g - expected)), 1e-12)
  gm <- cvp_gba2hspec(c(1, 2), matrix(c(1, 0.2), 2, 2, byrow = TRUE),
                       matrix(c(1, -0.5), 2, 2, byrow = TRUE), 16)
  expect_identical(dim(gm), c(2L, 9L))
  expect_lt(max(Mod(as.vector(gm[1, ]) - as.vector(g))), 1e-12)
  expect_lt(max(Mod(as.vector(gm[2, ]) - 2 * as.vector(g))), 1e-12)
  expect_error(cvp_gba2hspec(1, "x", NULL, 16), "^gba2hspec: b and a")
  expect_error(cvp_gba2hspec(numeric(0), 1, NULL, 16), "^gba2hspec: g must be a single number")
})

test_that("spectral helpers preserve magnitude and validate inputs", {
  fs <- 16000
  n <- 256
  t <- (0:(n - 1)) / fs
  x <- 0.5 * cos(2 * pi * 200 * t) + 0.25 * cos(2 * pi * 400 * t + 0.5)
  S <- stats::fft(x)
  hs <- cvp_spec2hspec(S)
  expect_lt(max(Mod(as.vector(hs) - as.vector(S[1:(n / 2 + 1)]))), 1e-12)
  expect_error(cvp_spec2hspec(complex(0, length = 7)), "^spec2hspec: odd length")
  expect_error(cvp_spec2hspec("x"), "^spec2hspec: ")

  expect_lt(max(Mod(cvp_delay2spec(0, 8) - 1)), 1e-12)
  expect_lt(max(Mod(cvp_delay2spec(1, 8) - exp(1i * 2 * pi * (0:7) / 8))), 1e-12)

  sm <- cvp_spec2minphasespec(S)
  expect_named(sm, c("M", "lM"))
  expect_length(sm$M, n)
  expect_length(sm$lM, n)
  expect_lt(max(Mod(Mod(sm$M) - exp(Re(sm$lM)))), 1e-12)
  expect_true(all(is.finite(sm$M)) && all(is.finite(sm$lM)))
  expect_error(cvp_spec2minphasespec("x"), "^spec2minphasespec: ")
  hm <- cvp_hspec2minphasehspec(S[1:(n / 2 + 1)])
  expect_length(hm, n / 2 + 1)
  expect_lt(max(Mod(Mod(hm) - Mod(S[1:(n / 2 + 1)]))), 1e-12)
  expect_true(all(is.finite(cvp_hspec2minphaseloghspec(S[1:(n / 2 + 1)]))))

  de <- cvp_spec_derivative(16, fs)
  do <- cvp_spec_derivative(15, fs)
  expect_length(de, 16)
  expect_length(do, 15)
  expect_true(all(Re(de) == 0) && all(Re(do) == 0))
  expect_lt(Im(de[2]), 0)
  expect_gt(Im(de[16]), 0)
  expect_gt(Im(do[2]), 0)
  expect_lt(abs(Im(de[2]) - (-2 * pi * fs / 16)), 1e-8)
  expect_lt(abs(Im(do[2]) - (2 * pi * fs / 15)), 1e-8)

  set.seed(1)
  r1 <- cvp_replacezeros(c(0, 1, 0, -2))
  set.seed(1)
  r2 <- cvp_replacezeros(c(0, 1, 0, -2))
  expect_identical(r1, r2)
  expect_equal(r1[c(2, 4)], c(1, -2), tolerance = 0)
  expect_true(all(r1[c(1, 3)] != 0) && all(abs(r1[c(1, 3)]) < 1e-12))
  expect_error(cvp_replacezeros("x"), "^replacezeros: ")
  cm <- cvp_circmap()
  expect_identical(dim(cm), c(64L, 3L))
  expect_true(all(cm >= 0 & cm <= 1))
})

test_that("wrapped-normal density and estimator follow analytic identities", {
  x <- seq(-pi, pi, length.out = 1000)
  pdf <- cvp_wrappednormpdf(x, 0.3, 0.5)
  cdf <- cvp_wrappednormcdf(x, 0.3, 0.5)
  expect_equal(sum(pdf) * diff(x[1:2]), 1, tolerance = 1e-6)
  expect_lt(max(abs(cvp_wrappednormpdf(x + 2 * pi, 0.3, 0.5) - pdf)), 1e-12)
  expect_true(all(diff(cdf) >= 0))
  expect_true(all(cdf >= -1e-6 & cdf <= 1 + 1e-6))
  expect_lt(max(abs((cvp_wrappednormcdf(x + 2 * pi, 0.3, 0.5) - cdf) - 1)), 1e-12)
  expect_equal(cvp_wrappednormcdf(c(-0.1, 0.1), 0, 0), c(0, 1), tolerance = 0)
  expect_true(all(is.nan(cvp_wrappednormpdf(c(0, 1), 0, -1))))
  expect_true(all(is.nan(cvp_wrappednormcdf(c(0, 1), 0, -1))))

  set.seed(2)
  ang <- cvp_wrappednormrnd(0.4, 0.3, 2000)
  est <- cvp_wrappednormestim(ang)
  expect_named(est, c("m", "s"))
  expect_lt(abs(est$m - 0.4), 0.05)
  expect_lt(abs(est$s - 0.3), 0.05)
  set.seed(2)
  a1 <- cvp_wrappednormrnd(0, 1, 5, pregen = TRUE)
  set.seed(2)
  a2 <- cvp_wrappednormrnd(0, 1, 5, pregen = TRUE)
  expect_identical(a1, a2)
  expect_error(cvp_wrappednormestim("x"), "^wrappednormestim: angles must be numeric")
})

test_that("interpolation helpers reproduce knots and validate arguments", {
  expect_equal(cvp_interp1_fixnan(c(NA, NA, 1, NA, 3, NA)), c(1, 1, 1, 3, 3, 3))
  expect_equal(cvp_interp1_fixnan(c(NA, 0, NA, 3, NA), "linear"),
               c(-1.5, 0, 1.5, 3, 4.5), tolerance = 1e-12)
  expect_error(cvp_interp1_fixnan(c(NaN, NaN)), "^interp1_fixnan: ")
  expect_error(cvp_interp1_fixnan("x"), "^interp1_fixnan: ")

  values <- cbind(time = c(0, 1, 2), a = c(10, 20, 30), b = c(1, 4, 9))
  out <- cvp_interp1td(values, c(0, 0.5, 2))
  expect_identical(dim(out), c(3L, 3L))
  expect_equal(out[, 1], c(0, 0.5, 2))
  expect_equal(out[1, -1], c(10, 1))
  expect_equal(out[3, -1], c(30, 9))
  expect_equal(out[2, -1], c(15, 2.5), tolerance = 1e-12)
  outlog <- cvp_interp1td(values, c(0, 0.5, 2), log, exp)
  expect_equal(outlog[2, 2], sqrt(200), tolerance = 1e-12)
  expect_equal(outlog[2, 3], 2, tolerance = 1e-12)
  expect_error(cvp_interp1td(matrix(1:4, ncol = 1), 1), "^interp1td: values")
  expect_error(cvp_interp1td(values, 1, log), "^interp1td: fn and ifn")

  X <- cbind(c(1, 3, 5))
  expect_equal(as.vector(cvp_irregsampling2uniformsampling(c(0, 1, 2), X, c(0, 1, 2))),
               c(1, 3, 5), tolerance = 0)
  expect_equal(as.vector(cvp_irregsampling2uniformsampling(c(0, 1, 2), X, c(-1, 0, 2, 3), def = -9)),
               c(-9, 1, 5, -9), tolerance = 0)
  Xlog <- cbind(c(10, 20))
  expect_equal(as.vector(cvp_irregsampling2uniformsampling(c(0, 2), Xlog, c(0, 1, 2), log, exp)),
               c(10, sqrt(200), 20), tolerance = 1e-10)
  expect_error(cvp_irregsampling2uniformsampling(c(0, 1, 2), c(1, 2), c(0, 1)),
               "^irregsampling2uniformsampling: X needs")

  Xh <- matrix(1:10, nrow = 2, ncol = 5)
  f0s <- rbind(c(0, 100), c(0.01, 100))
  hs <- cvp_harmscale2hertzscale(Xh, f0s, 16000, 16, dcval = 1)
  expect_named(hs, c("X", "F"))
  expect_identical(dim(hs$X), c(2L, 9L))
  expect_length(hs$F, 9L)
  expect_equal(hs$F, 16000 * (0:8) / 16)
  expect_error(cvp_harmscale2hertzscale(1:3, cbind(0, 100), 16000, 16),
               "^harmscale2hertzscale: X and f0s")
  expect_error(cvp_harmscale2hertzscale(Xh, f0s, 16000, 16, NULL, NULL, NULL, "linear", "bad"),
               "^harmscale2hertzscale: extrap")
  expect_identical(dim(cvp_harmscale2hertzscale(Xh, f0s, 16000, 16, NULL, NULL, NULL,
                                                "linear", -1)$X), c(2L, 9L))

  fs <- 16000
  expect_equal(as.vector(cvp_gen_analysis_times(numeric(1600), fs, 0, TRUE, 0, 0.01)),
               seq(0.01, 0.09, by = 0.01), tolerance = 1e-12)
  f0tab <- matrix(c(0.02, 0.04, 0.06, 120, 120, 120), ncol = 2)
  expect_equal(as.vector(cvp_gen_analysis_times(numeric(1600), fs, 0, TRUE, 1, f0tab, 2)),
               seq(0.02, 0.05, by = 0.01), tolerance = 1e-12)
  expect_equal(as.vector(cvp_gen_analysis_times(numeric(1600), fs, 0, TRUE, 1, f0tab, 1)),
               c(0.02, 0.04, 0.06), tolerance = 1e-12)
  tm2 <- as.vector(cvp_gen_analysis_times(numeric(1600), fs, 0, TRUE, 2, f0tab, 2))
  expect_true(all(diff(tm2) > 0))
  expect_lt(abs(stats::median(diff(tm2)) - 1 / (2 * 120)), 1e-3)
  expect_error(cvp_gen_analysis_times(numeric(1600), fs, 0), "^gen_analysis_times: method must be")
  expect_error(cvp_gen_analysis_times(numeric(1600), fs, 0, TRUE, 1, matrix(1:3, ncol = 1), 2),
               "f0 table must be a matrix")
  expect_error(cvp_gen_analysis_times(numeric(1600), fs, 0, TRUE, 1, 1:3, 1),
               "f0 table must be a matrix")
  expect_error(cvp_gen_analysis_times(numeric(1600), fs, 0, TRUE, 2,
                                      matrix(c(0, 0, 0.1, 0), ncol = 2, byrow = TRUE), 2),
               "no valid f0 value")
  expect_error(cvp_gen_analysis_times(numeric(1600), fs, 0, TRUE, 2,
                                      matrix(c(0, -50, 0.1, -50), ncol = 2, byrow = TRUE), 2),
               "negative f0 would never advance")
})
