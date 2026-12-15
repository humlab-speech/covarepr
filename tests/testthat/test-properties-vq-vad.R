# Analytic, metamorphic and edge properties for the voice-quality (M1) and
# voice-activity (M2) families.

test_that("peakslope frame geometry, scaling and silence", {
  fs <- 16000
  v <- contract_vowel(fs, 0.4, 120)
  ps <- cvp_peakslope(v, fs)
  expect_identical(colnames(ps), c("time", "slope"))
  expect_true(all(is.finite(ps)))
  expect_true(all(diff(ps[, 1]) > 0))
  expect_equal(diff(ps[, 1]), rep(0.01, nrow(ps) - 1), tolerance = 1e-12)
  expect_equal(ps[, 2], cvp_peakslope(9 * v, fs)[, 2], tolerance = 1e-10)
  silent <- cvp_peakslope(numeric(8000), fs)
  expect_true(all(silent[, 2] == 0))
})

test_that("mdq is invariant to GCI order and duplicates and zero outside", {
  fs <- 16000
  v <- contract_vowel(fs, 0.4, 120)
  g <- cvp_gci_sedreams(v, fs, 120, 1)$gci
  g <- g[g > 0]
  res <- as.numeric(seq_len(length(v)) %% round(fs / 120) == 0)
  m <- cvp_mdq(res, fs, g)
  expect_identical(ncol(m), 2L)
  expect_equal(nrow(m), length(unique(g)))
  expect_true(all(is.finite(m)))
  expect_true(all(m[, 2] >= 0))
  expect_false(is.unsorted(m[, 1]))
  set.seed(1)
  gs <- sample(g)
  expect_equal(cvp_mdq(res, fs, gs), m, tolerance = 0)
  gd <- sort(c(g, g[1:2]))
  expect_equal(cvp_mdq(res, fs, gd), m, tolerance = 0)
  out <- cvp_mdq(res, fs, c(0.001, length(v) / fs + 1))
  expect_true(all(out[, 2] == 0))
})

test_that("cpp is scale invariant with integer sample positions and option variants", {
  fs <- 16000
  v <- contract_vowel(fs, 0.4, 120)
  c1 <- cvp_cpp(v, fs)
  c10 <- cvp_cpp(10 * v, fs)
  expect_identical(colnames(c1), c("CPP", "sample"))
  expect_equal(c1[, 1], c10[, 1], tolerance = 1e-6)
  expect_true(all(c1[, 2] == trunc(c1[, 2])))
  expect_true(all(c1[, 2] >= 1 & c1[, 2] <= length(v)))
  expect_true(all(is.finite(c1)))
  cs <- cvp_cpp(v, fs, smoothOpt = TRUE)
  cn <- cvp_cpp(v, fs, FALSE, "nonorm")
  expect_identical(ncol(cs), 2L)
  expect_identical(ncol(cn), 2L)
  expect_true(all(is.finite(cs[, 1])))
  expect_true(all(is.finite(cn[, 1])))
})

test_that("get_vq_params returns bounded streams on the GCI grid", {
  fs <- 16000
  v <- contract_vowel(fs, 0.4, 120)
  g <- cvp_gci_sedreams(v, fs, 120, 1)$gci
  g <- sort(unique(g[g > 0]))
  gf <- covarepr:::cvp_filter(1, c(1, -0.99), v)
  vq <- cvp_get_vq_params(gf, v, fs, g)
  expect_named(vq, c("NAQ", "QOQ", "H1H2", "HRF", "PSP"))
  for (nm in names(vq)) {
    expect_identical(dim(vq[[nm]]), c(length(g), 2L))
    expect_identical(colnames(vq[[nm]]), c("time", "value"))
    expect_true(all(is.finite(vq[[nm]])))
    expect_true(max(abs(vq[[nm]][, 1] - g)) <= 1 / fs + 1e-12)
  }
  expect_true(all(vq$NAQ[, 2] >= 0))
  expect_true(all(vq$QOQ[, 2] >= 0))
  expect_true(all(vq$HRF[, 2] >= 0))
})

test_that("se_vq returns sorted in-range closure instants deterministically", {
  fs <- 16000
  v <- contract_vowel(fs, 0.4, 120)
  s <- suppressWarnings(cvp_se_vq(v, fs, 120))
  expect_true(is.numeric(s) && length(s) >= 1L)
  expect_true(all(is.finite(s)))
  expect_false(is.unsorted(s, strictly = TRUE))
  expect_true(all(s >= 0 & s <= length(v) / fs))
  expect_identical(s, suppressWarnings(cvp_se_vq(v, fs, 120)))
  expect_identical(s, suppressWarnings(cvp_se_vq(v, fs, 120, rep(0, length(v)))))
})

test_that("detect_creaky_voice keeps probabilities, decisions and samples consistent", {
  fs <- 16000
  v <- contract_vowel(fs, 0.4, 120)
  cr <- cvp_detect_creaky_voice(v, fs)
  expect_named(cr, c("creak_pp", "creak_bin"))
  expect_identical(dim(cr$creak_pp), dim(cr$creak_bin))
  expect_identical(ncol(cr$creak_pp), 2L)
  expect_true(all(cr$creak_pp[, 1] >= 0 & cr$creak_pp[, 1] <= 1))
  expect_true(all(cr$creak_bin[, 1] %in% 0:1))
  expect_identical(cr$creak_pp[, 2], cr$creak_bin[, 2])
  expect_true(all(cr$creak_pp[, 2] == trunc(cr$creak_pp[, 2])))
  expect_true(all(cr$creak_pp[, 2] >= 1 & cr$creak_pp[, 2] <= length(v)))
  expect_identical(cr, cvp_detect_creaky_voice(v, fs))
  expect_error(cvp_detect_creaky_voice(numeric(8000), fs), "^creak: ")
})

test_that("VAD features respond to speech and silence and merge consistently", {
  fs <- 16000
  v <- contract_vowel(fs, 0.4, 120)
  sil <- numeric(8000)
  sr_v <- cvp_vad_srh(v, fs, 50, 500)
  sr_s <- cvp_vad_srh(sil, fs, 50, 500)
  expect_named(sr_v, c("SRHVal1", "SRHVal2"))
  expect_length(sr_v$SRHVal1, length(sr_v$SRHVal2))
  expect_true(all(sr_v$SRHVal1 >= 0) && all(sr_v$SRHVal2 >= 0))
  expect_true(max(sr_v$SRHVal1) > 0 && max(sr_v$SRHVal2) > 0)
  expect_true(all(sr_s$SRHVal1 == 0) && all(sr_s$SRHVal2 == 0))

  mf_v <- cvp_vad_mfcc(v, fs)
  expect_identical(nrow(mf_v), 13L)
  expect_true(all(is.finite(mf_v)))
  expect_true(max(abs(rowMeans(mf_v))) < 1e-10)
  # MATLAB parity: the log spectrum of digital silence is NaN.
  expect_true(all(is.na(cvp_vad_mfcc(sil, fs))))

  vd <- cvp_vad_drugman(v, fs)
  expect_named(vd, c("Outs_Final", "Outs_MFCC", "Outs_Sadjadi", "Outs_New", "t"))
  expect_true(all(vapply(vd, length, 0L) == length(vd$t)))
  expect_true(all(is.finite(vd$Outs_Final)))
  expect_true(all(vd$Outs_Final >= 0 & vd$Outs_Final <= 1))
  expect_equal(vd$Outs_Final,
               (vd$Outs_MFCC * vd$Outs_Sadjadi * vd$Outs_New)^(1 / 3),
               tolerance = 1e-12)
  expect_equal(diff(vd$t), rep(0.01, length(vd$t) - 1), tolerance = 1e-12)
  expect_true(all(is.na(cvp_vad_drugman(sil, fs)$Outs_Final)))

  # Resampling to 16 kHz gives the same frame count for the same duration.
  vd8 <- cvp_vad_drugman(contract_vowel(8000, 0.4, 120), 8000)
  expect_identical(length(vd8$t), length(vd$t))
  expect_lt(abs(tail(vd8$t, 1) - tail(vd$t, 1)), 0.01)
})
