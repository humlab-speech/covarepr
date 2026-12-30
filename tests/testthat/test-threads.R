# OpenMP results must not depend on covarepr.threads. Each helper restores the option.
with_threads <- function(n, expr) {
  old <- options(covarepr.threads = n)
  on.exit(options(old), add = TRUE)
  force(expr)
}

test_that(".threads validates covarepr.threads", {
  x <- contract_vowel(16000, 0.1, 120)
  for (bad in list(0, -1, NA, NaN, Inf, 1.5, "2", c(1, 2))) {
    old <- options(covarepr.threads = bad)
    expect_error(cvp_peakslope(x, 16000), "covarepr.threads must be a positive whole number")
    options(old)
  }
  old <- options(covarepr.threads = NULL)
  on.exit(options(old), add = TRUE)
  expect_identical(covarepr:::.threads(), 2L)
})

test_that("env_te, mcep_te and mdq/peakslope are identical across thread counts", {
  skip_if(cvp_test_threads() < 2L, "needs 2 or more cores")
  f <- fx_load("env_te", "default")
  r1 <- with_threads(1, cvp_env_te(f$S, f$order, f$mode, f$maxit, f$prec, f$pf, if (f$hasgamma == 1) f$gamma else NULL))
  r4 <- with_threads(cvp_test_threads(), cvp_env_te(f$S, f$order, f$mode, f$maxit, f$prec, f$pf, if (f$hasgamma == 1) f$gamma else NULL))
  expect_identical(r4, r1)

  m <- fx_load("mcep_te", "std")
  frames <- lapply(seq_len(nrow(m$S)), function(i) list(S = as.complex(m$S[i, ]), f0 = as.numeric(m$f0[i])))
  m1 <- with_threads(1, cvp_mcep_te(frames, m$fs, m$order))
  m4 <- with_threads(cvp_test_threads(), cvp_mcep_te(frames, m$fs, m$order))
  expect_identical(m4, m1)

  x <- contract_vowel(16000, 0.3, 120)
  gci <- seq(0.02, 0.28, by = 1 / 120)
  expect_identical(with_threads(cvp_test_threads(), cvp_mdq(x, 16000, gci)), with_threads(1, cvp_mdq(x, 16000, gci)))
  expect_identical(with_threads(cvp_test_threads(), cvp_peakslope(x, 16000)), with_threads(1, cvp_peakslope(x, 16000)))
})

test_that("HMPD cepstral compression is identical across thread counts", {
  skip_if(cvp_test_threads() < 2L, "needs 2 or more cores")
  o <- cvp_hmpd_options()
  o$dftlen <- 64
  o$amp_enc_method <- 2
  o$amp_log <- TRUE
  o$amp_logfn <- "frq2mel"
  o$amp_order <- 6
  o$pdm_log <- FALSE
  o$pdd_log <- FALSE
  AE <- matrix(seq(0.5, 2, length.out = 3 * 33), 3, 33)
  PDM <- matrix(0, 3, 33)
  PDD <- matrix(0.1, 3, 33)
  c1 <- with_threads(1, cvp_hmpd_features_compress(AE, PDM, PDD, 16000, o))
  c4 <- with_threads(cvp_test_threads(), cvp_hmpd_features_compress(AE, PDM, PDD, 16000, o))
  expect_identical(c4, c1)
})

test_that("full feature extraction is identical across thread counts", {
  skip_if(cvp_test_threads() < 2L, "needs 2 or more cores")
  f <- fx_load("COVAREP_feature_extraction", "std")
  f1 <- with_threads(1, { set.seed(1); suppressWarnings(cvp_covarep_feature_extraction(as.vector(f$x), f$fs, f$sample_rate)) })
  f4 <- with_threads(cvp_test_threads(), { set.seed(1); suppressWarnings(cvp_covarep_feature_extraction(as.vector(f$x), f$fs, f$sample_rate)) })
  expect_identical(f4$time, f1$time)
  expect_identical(f4$features, f1$features)
})
