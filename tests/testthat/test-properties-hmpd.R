# Analytic, metamorphic and edge properties for the HMPD vocoder family (M5).

test_that("hmpd options are independent and fillf0 interpolates in log-f0", {
  o <- cvp_hmpd_options()
  expect_true(o$f0max > o$f0min && o$f0min > 0)
  o$dftlen <- 128L
  expect_identical(cvp_hmpd_options()$dftlen, 1024)
  z <- cvp_fillf0(rbind(c(0, 0), c(0.01, 0)))
  expect_true(all(z[, 2] == 0))
  one <- cvp_fillf0(rbind(c(0, 100), c(0.01, 0), c(0.02, 0)))
  expect_true(all(one[, 2] == 100))
  geo <- cvp_fillf0(rbind(c(0, 100), c(0.01, 0), c(0.02, 200)))
  expect_equal(geo[, 2], c(100, sqrt(20000), 200), tolerance = 1e-8)
  ext <- cvp_fillf0(rbind(c(0, 0), c(0.01, 100), c(0.02, 200), c(0.03, 0)))
  expect_equal(ext[, 2], c(100, 100, 200, 200), tolerance = 1e-8)
  expect_error(cvp_fillf0(matrix(1:3, ncol = 1)), "^fillf0: ")
})

test_that("harmonic mappings and phase statistics follow their definitions", {
  h <- cvp_hlin2hlog(10, 100, 40)
  expect_length(h, 100L)
  expect_equal(head(h, 10), 1:10, tolerance = 0)
  expect_equal(tail(h, 1), 40, tolerance = 1e-12)
  expect_false(is.unsorted(h))
  expect_length(cvp_hlin2hlog(10, 5, 12), 5L)

  p <- cvp_philin2philog(c(0.2, 0.4), 2, 2, 2)
  expect_equal(p, c(0.2, 0.4), tolerance = 1e-12)
  hv <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)
  pv <- cvp_philin2philog(c(0.1, 0.2, 0.3, 0.4), hv)
  expect_length(pv, 4L)
  expect_true(all(is.finite(pv)))

  set.seed(1)
  pd <- matrix(stats::runif(20 * 8) * 2 * pi, 20, 8)
  for (nm in c("hmpd_phase_smooth", "hmpd_phase_mean", "hmpd_phase_deviation")) {
    fun <- get(paste0("cvp_", nm))
    a <- fun(pd, 3)
    b <- fun(pd + 2 * pi, 3)
    expect_identical(dim(a), dim(pd))
    expect_true(all(is.finite(a)))
    # deviation = sqrt(-2 log R) is ill-conditioned as R -> 1 (1 ulp in R gives ~1.5e-8), so compare its square
    if (nm == "hmpd_phase_deviation") {
      a <- a^2
      b <- b^2
    }
    expect_lt(max(abs(a - b)), 1e-12)
  }
  expect_true(all(cvp_hmpd_phase_deviation(pd, 3) >= 0))
  expect_true(all(abs(cvp_hmpd_phase_smooth(pd, 3)) <= pi + 1e-12))
  expect_true(all(abs(cvp_hmpd_phase_mean(pd, 3)) <= pi + 1e-12))
  const <- matrix(1.2, 20, 4)
  expect_equal(cvp_hmpd_phase_smooth(const, 3), const, tolerance = 1e-12)
  expect_equal(cvp_hmpd_phase_mean(const, 3), const, tolerance = 1e-12)
  expect_lt(max(abs(cvp_hmpd_phase_deviation(const, 3))), 1e-12)
  expect_error(cvp_hmpd_phase_mean(pd, NA), "^hmpd_phase_mean: nbat")
  expect_equal(cvp_hmpd_phase_pdd_correction(c(-0.5, 0.1, 0.5, 1.2, 2.5), 1),
               c(-0.5, 0.1, 0.5, 2, 2))
  expect_equal(cvp_hmpd_phase_pdd_correction(c(0.1, 0.5), Inf), c(0.1, 0.5))
})

test_that("amplitude and phase coding round-trips pass-through features", {
  fs <- 16000
  w <- contract_vowel(fs, 0.25, 120)
  f0s <- matrix(c(seq(0, 0.2, by = 0.02), rep(120, 11)), ncol = 2)
  sa <- cvp_sin_analysis(w, fs, f0s, list(frames_keepspec = FALSE))
  ae0 <- cvp_hmpd_amplitude_envelope_estimate(sa$frames, fs,
    list(dftlen = 256, amp_def = -300, amp_f0norm = FALSE, pd_vtf_rm = FALSE))
  ae1 <- cvp_hmpd_amplitude_envelope_estimate(sa$frames, fs,
    list(dftlen = 256, amp_def = -300, amp_f0norm = FALSE, pd_vtf_rm = TRUE))
  ae2 <- cvp_hmpd_amplitude_envelope_estimate(sa$frames, fs,
    list(dftlen = 256, amp_def = -300, amp_f0norm = TRUE, pd_vtf_rm = FALSE))
  expect_named(ae0, c("AE", "frames"))
  expect_identical(dim(ae0$AE), c(length(sa$frames), 129L))
  expect_true(all(is.finite(ae0$AE)) && all(ae0$AE > 0))
  expect_equal(ae2$AE, ae0$AE / sqrt(120), tolerance = 1e-12)
  expect_equal(nrow(ae1$frames[[1]]$sins), nrow(sa$frames[[1]]$sins) + 1L)
  expect_error(cvp_hmpd_amplitude_envelope_estimate(list(), fs,
    list(dftlen = 256, amp_def = -300, amp_f0norm = TRUE, pd_vtf_rm = FALSE)),
    "^hmpd_amplitude_envelope_estimate: frames")

  Hn <- ceiling(0.5 * fs / 120) + 1
  AE <- matrix(1, 2, Hn)
  PDM <- matrix(0.3, 2, Hn)
  PDD <- matrix(0.2, 2, Hn)
  oc <- list(amp_enc_method = 1, amp_log = FALSE, pdm_log = FALSE, pdd_log = FALSE,
             amp_order = 4, pdm_order = 4, pdd_order = 4, pdm_log_hb = 1, dftlen = 8)
  cc <- cvp_hmpd_features_compress(AE, PDM, PDD, fs, oc)
  expect_equal(cc$AE, AE, tolerance = 0)
  expect_equal(cc$PDM, PDM, tolerance = 0)
  expect_equal(cc$PDD, PDD, tolerance = 0)
  oc_bad <- oc
  oc_bad$amp_enc_method <- 2
  oc_bad$amp_log <- FALSE
  expect_error(cvp_hmpd_features_compress(AE, PDM, PDD, fs, oc_bad),
               "^hmpd_features_compress: linear cepstral")

  AEc <- matrix(1, 2, 513)
  Pc <- matrix(0.3, 2, 513)
  Dc <- matrix(0.2, 2, 513)
  oc2 <- list(amp_enc_method = 2, amp_log = TRUE, amp_logfn = NULL, amp_order = 6,
              pdm_log = FALSE, pdd_log = FALSE, pdm_order = 4, pdd_order = 4,
              pdm_log_hb = 8, dftlen = 1024)
  cc2 <- cvp_hmpd_features_compress(AEc, Pc, Dc, fs, oc2)
  expect_identical(dim(cc2$AE), c(2L, 7L))
  oc2bad <- oc2
  oc2bad$amp_logfn <- "bad"
  expect_error(cvp_hmpd_features_compress(AEc, Pc, Dc, fs, oc2bad),
               "^hmpd_features_compress: only the mel scale")

  f0u <- matrix(c(0, 0.005, 120, 120), ncol = 2)
  ad <- cvp_hmpd_amplitude_decompress(matrix(1, 2, Hn), f0u, fs,
    list(defdbamp = -300, enc = list(dftlen = 8, amp_enc_method = 0, amp_log = FALSE,
                                    amp_f0norm = FALSE)))
  expect_equal(ad$AH, matrix(1, 2, Hn), tolerance = 0)
  expect_true(all(ad$APH == 0))
  pdnull <- cvp_hmpd_phase_decompress(NULL, NULL, f0u, fs,
    list(pdv_corrthresh = 0.75, enc = list(dftlen = 1024, pdm_log = FALSE, pdd_log = FALSE)))
  expect_identical(dim(pdnull), c(2L, as.integer(1 + ceiling(0.5 * fs / 120))))
  expect_true(all(pdnull == 0))
  expect_error(cvp_hmpd_phase_decompress(NULL, matrix(0.1, 2, 5), f0u, fs,
    list(pdv_corrthresh = 0.75, enc = list(dftlen = 8, pdm_log = FALSE, pdd_log = TRUE))),
    "^hmpd_phase_decompress: compressed PDD")
})

test_that("HMPD analysis-synthesis preserves frame layout and energy envelope", {
  fs <- 16000
  w <- contract_vowel(fs, 0.25, 120)
  f0s <- matrix(c(seq(0, 0.2, by = 0.02), rep(120, 11)), ncol = 2)
  o <- cvp_hmpd_options()
  o$highpass <- NULL
  set.seed(4)
  h <- cvp_hmpd_analysis(w, fs, f0s, o)
  set.seed(4)
  h2 <- cvp_hmpd_analysis(w, fs, f0s, o)
  expect_named(h, c("f0s", "AE", "PDM", "PDD", "opt", "frames"))
  expect_identical(h$AE, h2$AE)
  expect_identical(h$PDM, h2$PDM)
  expect_identical(h$PDD, h2$PDD)
  expect_identical(dim(h$AE), c(nrow(h$f0s), 513L))
  expect_true(all(is.finite(h$AE)) && all(is.finite(h$PDM)) && all(is.finite(h$PDD)))

  oc3 <- list(amp_enc_method = 1, amp_log = FALSE, pdm_log = TRUE, pdd_log = TRUE,
              amp_order = 4, pdm_order = 8, pdd_order = 4, pdm_log_hb = 8, dftlen = 1024)
  set.seed(1)
  cc3 <- cvp_hmpd_features_compress(h$AE, h$PDM, h$PDD, fs, oc3)
  expect_identical(dim(cc3$PDM), c(nrow(h$AE), 9L))
  expect_identical(dim(cc3$PDD), c(nrow(h$AE), 5L))

  pd <- cvp_hmpd_phase_decompress(h$PDM[1:2, , drop = FALSE], h$PDD[1:2, , drop = FALSE],
    h$f0s[1:2, , drop = FALSE], fs,
    list(pdv_corrthresh = 0.75, enc = list(dftlen = 1024, pdm_log = FALSE, pdd_log = FALSE)))
  expect_identical(dim(pd), c(2L, as.integer(1 + ceiling(0.5 * fs / min(h$f0s[, 2])))))
  expect_true(all(is.finite(pd)))

  set.seed(4)
  syn <- cvp_hmpd_synthesis(h$f0s, h$AE, h$PDM, h$PDD, fs, length(w), list(enc = h$opt))
  set.seed(4)
  syn2 <- cvp_hmpd_synthesis(h$f0s, h$AE, h$PDM, h$PDD, fs, length(w), list(enc = h$opt))
  expect_named(syn, c("syn", "opt"))
  expect_length(syn$syn, length(w))
  expect_true(all(is.finite(syn$syn)))
  expect_identical(syn$syn, syn2$syn)
  expect_gt(stats::sd(syn$syn) / stats::sd(w), 0.5)
  expect_lt(stats::sd(syn$syn) / stats::sd(w), 2)
  e0 <- stats::filter(w^2, rep(1 / 160, 160), sides = 2)
  e1 <- stats::filter(syn$syn^2, rep(1 / 160, 160), sides = 2)
  idx <- 160:(length(w) - 159)
  expect_gt(stats::cor(as.numeric(e0)[idx], as.numeric(e1)[idx], use = "complete.obs"), 0.5)

  set.seed(5)
  syn_null <- cvp_hmpd_synthesis(h$f0s, h$AE, NULL, NULL, fs, length(w), list(enc = h$opt))
  expect_length(syn_null$syn, length(w))
  expect_true(all(is.finite(syn_null$syn)))
  f0u <- h$f0s
  f0u[5, 2] <- 0
  set.seed(1)
  r1 <- cvp_hmpd_synthesis(f0u, h$AE, h$PDM, h$PDD, fs, length(w),
                          list(enc = h$opt, rps_randunvoiced = TRUE))
  set.seed(1)
  r2 <- cvp_hmpd_synthesis(f0u, h$AE, h$PDM, h$PDD, fs, length(w),
                          list(enc = h$opt, rps_randunvoiced = TRUE))
  expect_identical(r1$syn, r2$syn)

  set.seed(3)
  ha <- cvp_hmpd_analysis(w, fs, NULL, o)
  expect_identical(ncol(ha$f0s), 2L)
  expect_lt(abs(stats::median(ha$f0s[, 2]) - 120), 20)
  o_ref <- o
  o_ref$f0refine <- TRUE
  set.seed(3)
  hr <- cvp_hmpd_analysis(w, fs, NULL, o_ref)
  expect_true(all(is.finite(hr$f0s)))
  expect_warning(tryCatch(cvp_hmpd_analysis(numeric(8000), fs, NULL, o), error = function(e) e),
                 "no voiced segment")
  expect_error(cvp_hmpd_analysis(w, fs, matrix(0, 2, 1)), "^hmpd_analysis: f0s needs")

  o_pdm <- h$opt
  o_pdm$pdm_log <- TRUE
  expect_error(cvp_hmpd_synthesis(h$f0s, h$AE, h$PDM, h$PDD, fs, length(w),
                                 list(enc = o_pdm)),
               "^hmpd_phase_decompress: compressed PDM")
  o_pdd <- h$opt
  o_pdd$pdd_log <- TRUE
  expect_error(cvp_hmpd_synthesis(h$f0s, h$AE, h$PDM, h$PDD, fs, length(w),
                                 list(enc = o_pdd)),
               "^hmpd_phase_decompress: compressed PDD")
})
