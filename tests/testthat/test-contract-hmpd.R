# Contract and edge tests for the HMPD vocoder family (M5).
hmpd_small_opt <- function() {
  o <- cvp_hmpd_options()
  o$dftlen <- 256
  o$sin_nbat <- 2
  o$amp_enc_method <- 1
  o$pdm_log <- FALSE
  o$pdd_log <- FALSE
  o$sin$debug <- 0
  o$highpass <- NULL
  o
}

 test_that("hmpd_options exposes stable defaults that can be overridden", {
   o <- cvp_hmpd_options()
   expect_true(is.list(o))
   expect_true(all(c("f0min", "f0max", "dftlen", "sin", "amp_enc_method", "pdm_log",
                     "pdd_log", "sin_nbat", "usemex") %in% names(o)))
   expect_true(is.list(o$sin))
   expect_true(o$f0min > 0 && o$f0max > o$f0min)
   # Values of MATLAB R2025b hmpd_analysis.m's default option block (there is no separate
   # hmpd_options.m in COVAREP; hmpd_analysis() with no arguments returns this struct).
   expect_identical(o$f0min, 60)
   expect_identical(o$f0max, 440)
   expect_identical(o$f0refine, FALSE)
   expect_identical(o$highpass, NULL)
   expect_identical(o$sin$use_ls, TRUE)
   expect_identical(o$sin$fharmonic, TRUE)
   expect_identical(o$sin$fadapted, TRUE)
   expect_identical(o$sin_nbat, 4)
   expect_identical(o$dftlen, 1024)
   expect_identical(o$regularstepsize, 0.005)
   expect_identical(o$amp_enc_method, 1)
   expect_identical(o$amp_f0norm, TRUE)
   expect_identical(o$amp_log, FALSE)
   expect_identical(o$amp_order, 512)
   expect_identical(o$amp_logfn, "frq2mel")
   expect_identical(o$amp_def, -300)
   expect_identical(o$pd_vtf_rm, TRUE)
   expect_identical(o$dc_phase, 0)
   expect_identical(o$polarity_inv, FALSE)
   expect_identical(o$pdm_nbper, 6)
   expect_identical(o$pdm_log, FALSE)
   expect_identical(o$pdm_log_hb, 8)
   expect_identical(o$pdm_order, 512)
   expect_identical(o$pdd_nbper, 2)
   expect_identical(o$pdd_log, FALSE)
   expect_identical(o$pdd_order, 512)
   expect_identical(o$usemex, FALSE)
 })

test_that("fillf0, hlin2hlog and philin2philog have interpolation and RNG contracts", {
  f <- matrix(c(0, 0.01, 0.02, 0.03, 0.04, 0, 0, 120, 0, 0), ncol = 2)
  r <- cvp_fillf0(f)
  expect_identical(dim(r), dim(f))
  expect_true(all(is.finite(r[, 2])) && all(r[, 2] == 120))
  expect_identical(cvp_fillf0(f) |> nrow(), 5L)
  contract_expect_error(cvp_fillf0(1:3), "fillf0")
  contract_expect_error(cvp_fillf0(matrix(1:3, ncol = 1)), "fillf0")

  h <- cvp_hlin2hlog(10, 100, 40)
  expect_length(h, 100L)
  expect_true(all(is.finite(h)))
  contract_expect_error(cvp_hlin2hlog("x", 100, 40), "hlin2hlog")

  set.seed(1); p1 <- cvp_philin2philog(c(0, 1, 2), 10, 100, 40)
  set.seed(1); p2 <- cvp_philin2philog(c(0, 1, 2), 10, 100, 40)
  expect_identical(p1, p2)
  expect_length(p1, 40L)
  expect_true(all(is.finite(p1)))
  contract_expect_error(cvp_philin2philog(c(1, 2), 10, 100, 0), "philin2philog")
  contract_expect_error(cvp_philin2philog("x", 10, 100, 40), "philin2philog")
})

test_that("phase statistics and PDD correction preserve shapes and finiteness", {
  PD <- matrix(seq(0, 0.8, length.out = 32), nrow = 8)
  for (nm in c("hmpd_phase_smooth", "hmpd_phase_mean", "hmpd_phase_deviation")) {
    fun <- get(paste0("cvp_", nm))
    r <- fun(PD, 2)
    expect_identical(dim(r), dim(PD))
    expect_true(all(is.finite(r)))
    contract_expect_error(fun("x", 2), nm)
  }
  expect_equal(cvp_hmpd_phase_pdd_correction(c(0.1, 0.5, 1.2), 1), c(0.1, 0.5, 2.0))
  expect_true(all(is.finite(cvp_hmpd_phase_pdd_correction(c(0.1, 0.5, 1.2), Inf))))
  contract_expect_error(cvp_hmpd_phase_pdd_correction("x", 1), "hmpd_phase_pdd_correction")
})

test_that("amplitude envelope estimate, compression and decompression have shape contracts", {
  fs <- 16000
  w <- contract_vowel(fs, 0.25, 120)
  f0s <- matrix(c(seq(0, 0.2, by = 0.02), rep(120, 11)), ncol = 2)
  o <- hmpd_small_opt()
  sa <- cvp_sin_analysis(w, fs, f0s, list(frames_keepspec = FALSE))
  ae <- cvp_hmpd_amplitude_envelope_estimate(sa$frames, fs, list(
    dftlen = 256, amp_def = -300, amp_f0norm = TRUE, pd_vtf_rm = FALSE))
  expect_named(ae, c("AE", "frames"))
  expect_identical(dim(ae$AE), c(length(sa$frames), 129L))
  expect_true(all(is.finite(ae$AE)))
  contract_expect_error(cvp_hmpd_amplitude_envelope_estimate(list(), fs, list()), "hmpd_amplitude_envelope_estimate")
  contract_expect_error(cvp_hmpd_amplitude_envelope_estimate(sa$frames, fs, list(dftlen = 256)), "hmpd_amplitude_envelope_estimate")

  AE <- matrix(1, 2, 5); PDM <- matrix(0, 2, 5); PDD <- matrix(0.1, 2, 5)
  oc <- list(amp_enc_method = 1, amp_log = FALSE, pdm_log = FALSE, pdd_log = FALSE,
             amp_order = 4, pdm_order = 4, pdd_order = 4, pdm_log_hb = 1, dftlen = 8)
  cc <- cvp_hmpd_features_compress(AE, PDM, PDD, fs, oc)
  expect_named(cc, c("AE", "PDM", "PDD"))
  expect_equal(cc$AE, AE); expect_equal(cc$PDM, PDM); expect_equal(cc$PDD, PDD)
  oc_bad <- oc; oc_bad$amp_enc_method <- 2; oc_bad$amp_log <- FALSE
  contract_expect_error(cvp_hmpd_features_compress(AE, PDM, PDD, fs, oc_bad), "hmpd_features_compress")
  expect_error(cvp_hmpd_features_compress(AE, PDM, PDD, fs, list(amp_enc_method = 2, amp_log = FALSE)))

  # Amplitude decompression with method 0 (pass-through) needs 1 + Hmax columns.
  f0u <- matrix(c(0, 0.005, 120, 120), ncol = 2)
  Hmax <- ceiling(0.5 * fs / 120)
  AEu <- matrix(1, nrow = 2, ncol = 1 + Hmax)
  ad <- cvp_hmpd_amplitude_decompress(AEu, f0u, fs, list(
    defdbamp = -300, enc = list(dftlen = 8, amp_enc_method = 0, amp_log = FALSE, amp_f0norm = FALSE)))
  expect_named(ad, c("AH", "APH"))
  expect_identical(nrow(ad$AH), 2L)
  contract_expect_error(cvp_hmpd_amplitude_decompress(AEu, f0u, fs, list(defdbamp = -300)), "hmpd_amplitude_decompress")
  contract_expect_error(cvp_hmpd_amplitude_decompress(AEu, f0u, fs, list(
    defdbamp = -300, enc = list(dftlen = 8, amp_enc_method = 2, amp_log = TRUE, amp_f0norm = FALSE))), "hmpd_amplitude_decompress")
})

test_that("phase decompression, analysis and synthesis have end-to-end contracts", {
  fs <- 16000
  w <- contract_vowel(fs, 0.25, 120)
  f0s <- matrix(c(seq(0, 0.2, by = 0.02), rep(120, 11)), ncol = 2)
  o <- hmpd_small_opt()
  set.seed(1); h <- cvp_hmpd_analysis(w, fs, f0s, o)
  expect_true(all(c("f0s", "AE", "PDM", "PDD") %in% names(h)))
  expect_true(all(is.finite(h$AE)))
  contract_expect_error(cvp_hmpd_analysis(w, fs, matrix(0, 2, 1)), "hmpd_analysis")
  contract_expect_error(cvp_hmpd_analysis(w, fs, f0s, list(highpass = list())), "hmpd_analysis")

  set.seed(1); syn <- cvp_hmpd_synthesis(h$f0s, h$AE, h$PDM, h$PDD, fs, length(w),
    list(enc = h$opt, amp_minphasegain = 1, pd_gain = 1, rps_randunvoiced = FALSE,
         pdv_corrthresh = 0.75, defdbamp = -300))
  expect_named(syn, c("syn", "opt"))
  expect_length(syn$syn, length(w))
  expect_true(all(is.finite(syn$syn)))
  contract_expect_error(cvp_hmpd_synthesis(matrix(0, 1, 2), h$AE, h$PDM, h$PDD, fs), "hmpd_synthesis")
  expect_error(cvp_hmpd_synthesis(h$f0s, h$AE, h$PDM, h$PDD, fs, 1))

  f0u <- matrix(c(0, 0.005, 120, 120), ncol = 2)
  pd <- cvp_hmpd_phase_decompress(NULL, NULL, f0u, fs, list(
    pdv_corrthresh = 0.75, enc = list(dftlen = 8, pdm_log = FALSE, pdd_log = FALSE)))
  expect_true(is.matrix(pd) && nrow(pd) == 2L)
  contract_expect_error(cvp_hmpd_phase_decompress(NULL, matrix(0.1, 2, 5), f0u, fs,
    list(pdv_corrthresh = 0.75, enc = list(dftlen = 8, pdm_log = FALSE, pdd_log = TRUE))), "hmpd_phase_decompress")
})
