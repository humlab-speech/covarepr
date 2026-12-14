# Metamorphic and analytic properties for the new capability families.
test_that("formant tracking recovers the resonances of a synthetic vowel", {
  fs <- 16000
  w <- contract_vowel(fs, 0.5, 120)
  r <- cvp_formant_cgdzp(w, fs)
  fp <- r$formantPeaks[is.finite(r$formantPeaks[, 1]) & r$formantPeaks[, 1] > 0, , drop = FALSE]
  expect_true(nrow(fp) >= 1L)
  expect_true(any(abs(fp[, 1] - 700) < 150), info = paste("F1:", toString(head(fp[, 1]))))
  expect_true(any(abs(fp[, 2] - 1200) < 150), info = paste("F2:", toString(head(fp[, 2]))))
})

test_that("sinusoidal analysis and synthesis agree on a pure tone", {
  fs <- 16000
  f0 <- 300
  w <- contract_sine(fs, 0.2, f0)
  f0s <- matrix(c(seq(0.02, 0.18, by = 0.01), rep(f0, 17)), ncol = 2)
  a <- cvp_sin_analysis(w, fs, f0s, list(fuse = FALSE))
  expect_true(length(a$frames) >= 1L)
  fr <- a$frames[[1]]
  expect_true(any(abs(fr$sins[1, ] - f0) < 5), info = paste(fr$sins[1, ], collapse = ","))
  j <- which.min(abs(fr$sins[1, ] - f0))
  expect_gt(fr$sins[2, j], 0.25)

  sins <- rbind(c(0, f0, 2 * f0), c(1, 0.5, 0.25), c(0, pi / 4, -pi / 4))
  q <- cvp_sin2sig(sins, fs, 64)
  expected <- rowSums(rep(sins[2, ], each = 64) *
    cos(2 * pi * (q$t %o% sins[1, ]) + rep(sins[3, ], each = 64)))
  expect_equal(q$s, expected, tolerance = 1e-12)
})

test_that("env_interp reproduces amplitudes at the sinusoidal knots", {
  fs <- 16000
  dftlen <- 256
  bins <- fs * (0:(dftlen / 2)) / dftlen
  f <- bins[c(9, 17, 25, 33, 41, 49)]
  amp <- c(1, 0.7, 0.4, 0.25, 0.1, 0.05)
  s <- rbind(f, amp)
  e <- cvp_env_interp(s, fs, dftlen, 0, "linear")
  idx <- match(f, bins)
  expect_true(all(idx > 0))
  expect_equal(as.numeric(e[idx, 1]), amp, tolerance = 1e-10)
})

test_that("EGG decom recovers the supplied f0 across synthetic waveforms", {
  fs <- 16000
  for (f0 in c(100, 180)) for (oq in c(0.45, 0.65)) {
    e <- contract_egg_wave(fs, 0.12, f0, oq, noise = 0.005)
    de <- c(0, diff(e))
    r <- cvp_decom(de[1:320], fs, f0, "max")
    expect_equal(r$f0, f0)
    expect_true(is.finite(r$Oq) && r$Oq >= 0 && r$Oq <= 1)
    s <- suppressWarnings(cvp_oq_egg(e[1:320], fs, f0, "35"))
    expect_equal(s$f0, f0)
    expect_true(is.finite(s$Oq) && s$Oq >= 0 && s$Oq <= 1)
  }
})

test_that("HMPD analysis-synthesis is deterministic and stays finite", {
  fs <- 16000
  w <- contract_vowel(fs, 0.25, 120)
  f0s <- matrix(c(seq(0, 0.2, by = 0.02), rep(120, 11)), ncol = 2)
  o <- cvp_hmpd_options()
  o$dftlen <- 256; o$sin_nbat <- 2; o$amp_enc_method <- 1
  o$pdm_log <- FALSE; o$pdd_log <- FALSE; o$sin$debug <- 0; o$highpass <- NULL
  set.seed(2); a1 <- cvp_hmpd_analysis(w, fs, f0s, o)
  set.seed(2); a2 <- cvp_hmpd_analysis(w, fs, f0s, o)
  expect_identical(a1$AE, a2$AE)
  expect_identical(a1$PDM, a2$PDM)
  set.seed(2); s <- cvp_hmpd_synthesis(a1$f0s, a1$AE, a1$PDM, a1$PDD, fs, length(w),
    list(enc = a1$opt, amp_minphasegain = 1, pd_gain = 1, rps_randunvoiced = FALSE,
         pdv_corrthresh = 0.75, defdbamp = -300))
  expect_length(s$syn, length(w))
  expect_true(all(is.finite(s$syn)))
})

test_that("new analytic procedures remain well behaved across sampling rates", {
  for (fs in c(8000, 22050, 44100, 48000)) {
    w <- contract_vowel(fs, 0.3, 120)
    r <- cvp_formant_cgdzp(w, fs)
    fp <- r$formantPeaks[is.finite(r$formantPeaks[, 1]) & r$formantPeaks[, 1] > 0, , drop = FALSE]
    expect_true(nrow(fp) >= 1L, info = paste("formant fs", fs))
    expect_true(any(abs(fp[, 1] - 700) < 200), info = paste("F1 fs", fs))
    expect_true(any(abs(fp[, 2] - 1200) < 200), info = paste("F2 fs", fs))

    s <- contract_sine(fs, 0.2, 300)
    f0s <- matrix(c(seq(0.02, 0.18, by = 0.01), rep(300, 17)), ncol = 2)
    a <- cvp_sin_analysis(s, fs, f0s, list(fuse = FALSE))
    expect_true(length(a$frames) >= 1L, info = paste("sin fs", fs))
    expect_true(any(abs(a$frames[[1]]$sins[1, ] - 300) < 5), info = paste("tone fs", fs))
  }
  for (fs in c(16000, 48000)) {
    e <- contract_egg_wave(fs, 0.12, 125, 0.6, noise = 0.005)
    de <- c(0, diff(e))
    r <- cvp_decom(de[1:round(0.02 * fs)], fs, 125, "max")
    expect_equal(r$f0, 125)
    expect_true(is.finite(r$Oq) && r$Oq >= 0 && r$Oq <= 1)
  }
})
