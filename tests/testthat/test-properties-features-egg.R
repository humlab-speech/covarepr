# Analytic and edge properties for the feature-extraction pipeline (M6) and
# EGG analysis (M7).

test_that("formant extraction returns sample-grid tracks and validates sampling", {
  fs <- 16000
  w <- contract_vowel(fs, 0.3, 120)
  fe <- suppressWarnings(cvp_covarep_formant_extraction(w, fs, 0.02))
  expect_named(fe, c("formants", "vowelSpace", "time"))
  expect_identical(dim(fe$formants), c(length(fe$time), 5L))
  expect_true(all(is.finite(fe$formants)))
  expect_true(all(fe$time >= 1 & fe$time <= length(w)))
  expect_equal(fe$time[1], round(0.02 / 2 * fs), tolerance = 0)
  expect_true(all(diff(fe$time) == round(0.02 * fs)))
  expect_error(cvp_covarep_formant_extraction(w, fs, 0), "^COVAREP_formant_extraction: sample_rate")
  expect_error(cvp_covarep_formant_extraction(numeric(50), fs),
               "^COVAREP_formant_extraction: the signal is shorter")
})

test_that("per-file feature extraction honours subsets, windows, orders and channels", {
  fs <- 16000
  w <- contract_vowel(fs, 1.0, 120)
  set.seed(1)
  pf <- suppressWarnings(cvp_covarep_feature_formant_extraction_perfile(w, fs, list(
    features = c("f0", "VUV", "MDQ", "peakSlope", "Rd", "MCEP", "HMPDM", "HMPDD",
                 "F", "vowelSpace", "NAQ", "HRF"),
    gender = 1, mcep_order = 4, hmpdm_order = 3, hmpdd_order = 2)))
  expect_identical(nrow(pf), 100L)
  expect_identical(names(pf)[1], "time")
  expect_equal(sum(grepl("^MCEP", names(pf))), 5)
  expect_equal(sum(grepl("^HMPDM", names(pf))), 4)
  expect_equal(sum(grepl("^HMPDD", names(pf))), 3)
  expect_equal(sum(grepl("^F[1-5]$", names(pf))), 5)
  expect_true(all(c("f0", "VUV", "MDQ", "peakSlope", "Rd", "Rd_conf", "vowelSpace",
                    "NAQ", "HRF") %in% names(pf)))
  expect_equal(diff(pf$time), rep(0.01, nrow(pf) - 1), tolerance = 1e-12)
  expect_true(all(is.finite(as.matrix(pf))))

  set.seed(1)
  pf2 <- suppressWarnings(cvp_covarep_feature_formant_extraction_perfile(w, fs,
    list(features = c("f0", "VUV"), start = 0.1, stop = 0.35)))
  expect_identical(dim(pf2), c(25L, 3L))
  expect_equal(diff(pf2$time), rep(0.01, 24), tolerance = 1e-12)
  expect_true(min(pf2$time) >= 0.1 - 1e-9 && max(pf2$time) <= 0.35 + 1e-9)
  set.seed(1)
  pfd <- suppressWarnings(cvp_covarep_feature_formant_extraction_perfile(w, fs,
    list(features = c("f0", "VUV"), feature_fs = 0.02)))
  expect_equal(diff(pfd$time), rep(0.02, nrow(pfd) - 1), tolerance = 1e-12)

  m <- cbind(rep(0, length(w)), w)
  set.seed(1)
  pc <- suppressWarnings(cvp_covarep_feature_formant_extraction_perfile(m, fs,
    list(features = c("f0", "VUV"), channel = 2)))
  set.seed(1)
  pv <- suppressWarnings(cvp_covarep_feature_formant_extraction_perfile(w, fs,
    list(features = c("f0", "VUV"))))
  expect_equal(pc$f0, pv$f0, tolerance = 0)
  expect_equal(pc$VUV, pv$VUV, tolerance = 0)

  w_short <- contract_vowel(fs, 0.4, 120)
  for (cfg in list(list(features = "Rd", fharmonic = FALSE),
                   list(features = "Rd", use_ls = TRUE, dftlen = 512),
                   list(features = "Rd", frames_keepspec = 512))) {
    set.seed(1)
    rr <- suppressWarnings(cvp_covarep_feature_formant_extraction_perfile(w_short, fs, cfg))
    expect_true(all(c("time", "Rd", "Rd_conf") %in% names(rr)))
    expect_true(all(is.finite(rr$Rd)))
  }
})

test_that("feature-extraction wrapper returns named features on the sample grid", {
  f <- fx_load("COVAREP_feature_extraction", "std")
  set.seed(1)
  r <- suppressWarnings(cvp_covarep_feature_extraction(as.vector(f$x), f$fs, f$sample_rate))
  expect_named(r, c("features", "time"))
  expect_identical(colnames(r$features), covarepr:::.cfe_names)
  expect_identical(nrow(r$features), length(r$time))
  expect_true(all(is.finite(r$features)))
  step <- round(f$sample_rate * f$fs)
  expect_true(all(abs(diff(r$time) - step) <= 1))
  expect_equal(r$time[1], round(f$sample_rate / 2 * f$fs), tolerance = 0)
  expect_true(all(r$features[, "VUV"] %in% c(0, 1)))
  v <- r$features[, "VUV"] == 1
  expect_true(any(v))
  expect_true(all(r$features[v, "F0"] >= 50 & r$features[v, "F0"] <= 500))
  expect_true(all(diff(r$time) > 0))
})

test_that("EGG peak detection, smoothing, rims and trimmer behave on known signals", {
  fs <- 16000
  x <- sin(2 * pi * 50 * (0:7999) / fs)
  p0 <- cvp_picdetect(x, 0)
  p5 <- cvp_picdetect(x, 0.5)
  expect_true(length(p0$ind) >= 1L)
  expect_true(length(p5$ind) <= length(p0$ind))
  expect_true(all(diff(p0$ind) > 0))
  expect_equal(p0$val, x[p0$ind], tolerance = 0)
  pulses <- numeric(2000)
  pulses[seq(1, 2000, by = 128)] <- 1
  pp <- cvp_picdetect(pulses, 128)
  expect_true(length(pp$ind) >= 2L)
  expect_true(all(diff(pp$ind) == 128))

  e <- contract_egg_wave(fs, 0.15, 150, 0.6, 0.005)
  de <- c(0, diff(e))
  expect_error(cvp_nombredepics(pulses[1:100], 125, fs, 100, 40),
               "^NombredePics: the correlation segment is too short")
  expect_true(is.numeric(cvp_nombredepics(de, 150, fs, 0.5, 40)))

  d <- c(0, 0, 1, 3, 1, 0, 0, -1, -3, -1, 0, 0, 2, 5, 2, 0, 0)
  expect_equal(cvp_smoo(2 * d, 2), 2 * cvp_smoo(d, 2), tolerance = 1e-12)
  expect_length(cvp_smoo(d, 2), length(d))
  r <- cvp_rim(d, 0.5)
  expect_identical(ncol(r), 2L)
  expect_true(all(r[, 1] >= 1 & r[, 2] > r[, 1]))
  expect_error(cvp_rim(c(0, 0, 1, 2, 3), 0.5), "^rim: no complete peak")
  expect_error(cvp_rim(c(0, 1, 2, 3), 0.5), "^rim: no single peak")
  expect_error(cvp_rim(c(3, 2, 1, 0), 0.5), "^rim: no single peak")
  sheet <- rbind(c(1, 2), c(3, 4), c(3, 5))
  tr <- cvp_trimmer(sheet)
  expect_equal(tr[3, ], c(0, 0))
  expect_equal(tr[1:2, ], sheet[1:2, ])
  expect_equal(cvp_trimmer(rbind(c(1, 2), c(3, 4))), rbind(c(1, 2), c(3, 4)))
})

test_that("multiple-closing codes and peak selection follow their rules", {
  fs <- 16000
  TGEI <- matrix(c(1, 0.5, 0.01, 2, 0.9, 0.0105, 3, 0.3, 0.02, 4, 0.7, 0.03),
                 nrow = 4, byrow = TRUE)
  expect_identical(cvp_detectmult(TGEI, 500), c(1, 3, 0, 0))
  TGEI3 <- matrix(c(1, 0.5, 0.01, 2, 0.9, 0.0105, 3, 0.3, 0.0108, 4, 0.7, 0.03),
                  nrow = 4, byrow = TRUE)
  expect_identical(cvp_detectmult(TGEI3, 500), c(1, 2, 3, 0))
  TGEI4 <- matrix(c(1, 0.5, 0.01, 2, 0.9, 0.0105, 3, 0.3, 0.0108, 4, 0.1, 0.011,
                    5, 0.7, 0.03), nrow = 5, byrow = TRUE)
  expect_identical(cvp_detectmult(TGEI4, 500), c(1, 2, 2, 3, 0))
  far <- TGEI[c(1, 3, 4), ]
  expect_identical(cvp_detectmult(far, 500), c(0, 0, 0))

  s <- cvp_simp(TGEI, c(1, 3, 0, 0), 0)
  expect_named(s, c("simppeak", "BUND"))
  expect_equal(s$simppeak[1, ], c(0.0105, 0.9), tolerance = 0)
  expect_equal(s$BUND, 2)
  expect_equal(cvp_simp(TGEI, c(1, 3, 0, 0), 1)$simppeak[1, ], c(0.01, 0.5), tolerance = 0)
  expect_equal(cvp_simp(TGEI, c(1, 3, 0, 0), 2)$simppeak[1, ], c(0.0105, 0.9), tolerance = 0)
  m3 <- cvp_simp(TGEI, c(1, 3, 0, 0), 3)$simppeak[1, 1]
  expect_true(m3 >= 0.01 && m3 <= 0.0105)
  expect_error(cvp_simp(TGEI, c(1, 3, 0, 0), 4), "^simp: method 4 selects no peak")
  expect_equal(cvp_simp(TGEI, c(0, 0, 0, 0), 4)$simppeak, TGEI[, c(3, 2)], tolerance = 0)
  expect_error(cvp_simp(TGEI, c(0, 0, 1, 2), 0),
               "^simp: a multiple closing is not terminated")
  expect_error(cvp_simp(TGEI, c(4, 0, 0, 0), 0),
               "^simp: inconsistent multiple-closing codes")
  expect_error(cvp_simp(TGEI, c(1, 5, 0, 0), 0),
               "^simp: inconsistent multiple-closing codes")

  sig <- c(0, 2, 0, 1.5, 0, 0, 1, 0, 3, 1, 0)
  rims <- matrix(c(1, 5, 6, 11), nrow = 2, byrow = TRUE)
  ap <- cvp_ampos(sig, rims, 1, 1 / fs, 0, 0.5)
  expect_named(ap, c("TGEI", "valid"))
  expect_identical(dim(ap$TGEI), c(2L, 3L))
  expect_equal(ap$TGEI[, 3], ap$TGEI[, 1] / fs, tolerance = 1e-12)
  expect_true(all(ap$valid %in% c(0, 2)))
  expect_identical(dim(cvp_ampos(sig, NULL, 1, 1 / fs, 0, 0.5)$TGEI), c(0L, 3L))
  expect_error(cvp_ampos("x", rims, 1, 1 / fs, 0, 0.5), "^AMPOS: ")
})

test_that("EGG decom and oq_egg recover f0 and open quotient", {
  fs <- 16000
  for (oq in c(0.35, 0.5, 0.65)) {
    e <- contract_egg_wave(fs, 0.2, 150, oq, 0)
    de <- c(0, diff(e))
    fr <- round(0.025 * fs)
    d <- cvp_decom(de[1:fr], fs, 150, "max")
    expect_named(d, c("Oq", "f0", "npicferm", "npicouver"))
    expect_equal(d$f0, 150, tolerance = 1e-8)
    expect_lt(abs(d$Oq - oq / 2), 0.02)
    o50 <- suppressWarnings(cvp_oq_egg(e[1:fr], fs, 150, "50"))
    o35 <- suppressWarnings(cvp_oq_egg(e[1:fr], fs, 150, "35"))
    oh <- suppressWarnings(cvp_oq_egg(e[1:fr], fs, 150, "howard"))
    expect_equal(o50$f0, 150, tolerance = 1e-8)
    expect_lt(abs(o50$Oq - oq / 2), 0.02)
    expect_lt(o35$Oq, o50$Oq)
    expect_true(oh$Oq >= 0 && oh$Oq <= 1)
  }
  s <- sin(2 * pi * 150 * (0:399) / fs)
  d_auto <- cvp_decom(s, fs, NULL, "max")
  expect_lt(abs(d_auto$f0 - 150), 5)
  expect_lt(abs(d_auto$Oq - 0.5), 0.05)
  d_range <- cvp_decom(s, fs, c(100, 200), "max")
  expect_lt(abs(d_range$f0 - 150), 5)
  o_auto <- suppressWarnings(cvp_oq_egg(s, fs, NULL, "50"))
  expect_lt(abs(o_auto$f0 - 150), 5)
  expect_lt(abs(o_auto$Oq - 0.5), 0.05)
  cd <- cvp_decom(rep(1, 400), fs, 150, "max")
  expect_equal(cd$Oq, 0)
  expect_equal(cd$f0, 150)
  expect_error(cvp_decom(rep(1, 10), fs, 150, "bad"), "^decom: method")
  expect_error(cvp_oq_egg(rep(1, 10), fs, 150, "bad"), "^oq_egg: the method")
  excl <- suppressWarnings(cvp_oq_egg(s, fs, c(20, 40), "50"))
  expect_equal(excl$f0, 0)
  expect_equal(excl$Oq, 0)
})

test_that("frame-wise EGG wrappers match manual frames and peakdet is self-consistent", {
  fs <- 16000
  e <- contract_egg_wave(fs, 0.15, 150, 0.6, 0.002)
  de <- c(0, diff(e))
  winLen <- 2 * round(0.01 * fs) + 1
  winShift <- round(0.005 * fs)
  starts <- seq(1, length(de) - winLen + 1, by = winShift - 1)
  atimes <- 0.5 * (starts + starts + winLen - 1) / fs
  ds <- cvp_decom_sig(de, fs, method = "max")
  expect_named(ds, c("Oq", "f0", "npicferm", "npicouver", "atimes"))
  expect_length(ds$Oq, length(starts))
  expect_equal(ds$atimes, atimes, tolerance = 1e-12)
  manual <- vapply(starts, function(st) cvp_decom(de[st:(st + winLen - 1)], fs, NULL, "max")$Oq, 0)
  expect_equal(ds$Oq, manual, tolerance = 0)
  expect_error(cvp_decom_sig(de, fs, f0s = 1:3), "^decom_sig: f0s")

  os <- cvp_oq_egg_sig(e, fs, 150, "50")
  expect_named(os, c("Oq", "f0", "atimes"))
  expect_length(os$Oq, length(starts))
  expect_equal(os$atimes, atimes, tolerance = 1e-12)
  manual_oq <- vapply(starts, function(st) {
    suppressWarnings(cvp_oq_egg(e[st:(st + winLen - 1)], fs, 150, "50"))$Oq
  }, 0)
  expect_equal(os$Oq, manual_oq, tolerance = 0)
  expect_true(all(os$f0 == 150))

  sig <- contract_egg_wave(fs, 0.2, 150, 0.6, 0.005)
  r <- cvp_peakdet(sig, fs, 500, 1, 0)
  expect_named(r, c("results", "SdSIG", "SIG", "dSIG"))
  expect_identical(r$SIG, sig)
  expect_equal(r$dSIG, diff(sig), tolerance = 0)
  expect_equal(r$SdSIG, cvp_smoo(diff(sig), 1), tolerance = 0)
  expect_equal(cvp_peakdet(sig, fs, 500, 0, 0)$SdSIG, diff(sig), tolerance = 0)
  expect_identical(ncol(r$results), 9L)
  expect_gt(nrow(r$results), 0L)
  expect_true(all(is.finite(r$results)))
  expect_equal(r$results[-nrow(r$results), 2], r$results[-1, 1], tolerance = 0)
  expect_equal(r$results[, 3], 1 / (r$results[, 2] - r$results[, 1]), tolerance = 1e-8)
  expect_true(all(r$results[, c(5, 7, 8, 9)] >= 0 & r$results[, c(5, 7, 8, 9)] <= 100))
  for (m in 0:3) {
    rm <- cvp_peakdet(sig, fs, 500, 1, m)
    expect_identical(dim(rm$results), dim(r$results))
    expect_true(all(is.finite(rm$results)))
  }
  expect_error(cvp_peakdet(sig, fs, 500, 1, 0.5), "^peakdet: Method")
})
