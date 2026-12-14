# Signal-level versions of COVAREP's feature_extraction scripts (plan M6). The MATLAB scripts read every
# wav file of a directory and save a .mat; here the computation takes a signal and returns the features.

.fs_grid <- function(n, fs, sample_rate) .colon(.mround(sample_rate / 2 * fs), .mround(sample_rate * fs), n)
.interp_rows <- function(M, n, grid) {
  # MATLAB: interp1(round(linspace(1, n, nrow(M))), M(:, m), grid) per column, NaN outside
  x <- .mround(seq(1, n, length.out = nrow(M)))
  vapply(seq_len(ncol(M)), function(m) cvp_interp1(x, M[, m], grid, "linear"), numeric(length(grid)))
}

#' Formant tracks and vowel space of a signal
#'
#' Corrects the polarity, tracks the formants with the chirp group delay zero-phase method
#' (`cvp_formant_cgdzp`, 30 ms frames) and computes the vowel space of the first two formants
#' (`cvp_get_vowel_space`). COVAREP's `COVAREP_formant_extraction` does this for every wav file of a
#' directory and saves the result as a .mat file.
#' @param x Signal (vector).
#' @param fs Sampling rate in Hz.
#' @param sample_rate Step of the output in seconds (default 0.01).
#' @return A list with `formants` (one row per output time, NaN replaced by 0, as COVAREP saves them),
#'   `vowelSpace` and `time` (the sample indices, 1-based, of the output rows).
#' @export
cvp_covarep_formant_extraction <- function(x, fs, sample_rate = 0.01) {
  fn <- "COVAREP_formant_extraction"
  x <- .signal(x, fn, "x"); fs <- .rate(fs, fn); sample_rate <- .number(sample_rate, fn, "sample_rate")
  if (!(sample_rate > 0)) .fail(fn, "sample_rate must be positive")
  grid <- .fs_grid(length(x), fs, sample_rate)
  x <- cvp_polarity_reskew(x, fs) * x
  fp <- cvp_formant_cgdzp(x, fs, 30, sample_rate * 1000)$formantPeaks
  if (!length(fp)) .fail(fn, "the signal is shorter than one analysis frame")
  fi <- .interp_rows(as.matrix(fp), length(x), grid)
  vs <- cvp_get_vowel_space(fi[, 1:2, drop = FALSE], gender = 1)$ratio
  fi[is.na(fi)] <- 0
  list(formants = fi, vowelSpace = vs, time = grid)
}

.cfe_names <- c("F0", "VUV", "NAQ", "QOQ", "H1H2", "PSP", "MDQ", "peakSlope", "Rd", "Rd_conf", "creak",
                paste0("MCEP_", 0:24), paste0("HMPDM_", 0:24), paste0("HMPDD_", 0:12))

.covarep_feature_extraction <- function(x, fs, sample_rate, rand) {
  fn <- "COVAREP_feature_extraction"
  x <- .signal(x, fn, "x"); fs <- .rate(fs, fn); sample_rate <- .number(sample_rate, fn, "sample_rate")
  if (!(sample_rate > 0)) .fail(fn, "sample_rate must be positive")
  F0min <- 50; F0max <- 500; d <- 0.99; MCEP_ord <- 24
  grid <- .fs_grid(length(x), fs, sample_rate)
  x <- cvp_polarity_reskew(x, fs) * x
  srh <- cvp_pitch_srh(x, fs, F0min, F0max, sample_rate * 1000)
  srh_f0 <- srh$F0s; srh_vuv <- srh$VUVDecisions; srh_time <- srh$time
  F0med <- stats::median(srh_f0[srh_f0 > F0min & srh_f0 < F0max & srh_vuv == 1])
  tx <- .mround(srh_time * fs)
  F0 <- cvp_interp1(tx, srh_f0, grid, "linear")
  VUV <- cvp_interp1(tx, srh_vuv, grid, "linear")
  VUV_int <- cvp_interp1(tx, srh_vuv, as.double(seq_along(x)), "linear")
  VUV[is.na(VUV)] <- 0; VUV_int[is.na(VUV_int)] <- 0
  VUV <- as.numeric(VUV >= 0.5)
  gci <- cvp_gci_sedreams(x, fs, F0med, 1)$gci
  gci <- .mround(gci * fs)
  gci <- gci[!(gci < 1 | is.na(gci) | is.infinite(gci))]
  gci <- gci[!(VUV_int[gci] < 0.5)]
  gci <- sort(unique(gci))
  p_gl <- 2 * .mround(fs / 4000)
  p_vt <- 2 * .mround(fs / 2000) + 4
  ia <- cvp_iaif_gci(x, fs, gci / fs, p_vt, p_gl, d, 1)
  res <- cvp_lpcresidual(x, 0.025 * fs, 0.005 * fs, fs / 1000 + 2)$res
  vq <- cvp_get_vq_params(ia$g, ia$gd, fs, gci / fs)
  MDQ <- cvp_mdq(res, fs, gci / fs)
  PS <- cvp_peakslope(x, fs)
  at <- function(M, col = 2) cvp_interp1(M[, 1] * fs, M[, col], grid, "linear")
  MDQi <- at(MDQ); PSi <- at(PS)
  srh_f0[srh_f0 == 0] <- 100
  frames <- cvp_sin_analysis(x, fs, cbind(srh_time, srh_f0), list(fharmonic = TRUE, use_ls = FALSE, dftlen = 4096, frames_keepspec = TRUE))$frames
  rds <- cvp_rd_msp(frames, fs)
  creak <- tryCatch({ cp <- cvp_detect_creaky_voice(x, fs)$creak_pp; cvp_interp1(cp[, 2], cp[, 1], grid, "linear") },
                    error = function(e) numeric(length(grid)))
  M <- length(frames)
  MCEP <- matrix(0, M, MCEP_ord + 1)
  TE <- .mround(0.5 * fs / vapply(frames, function(f) f$f0, 0))
  spec <- matrix(cvp_hspec2spec_raw(do.call(rbind, lapply(frames, function(f) as.complex(f$S))), TRUE), M)
  for (o in sort(unique(TE))) {
    idx <- which(TE == o)
    E <- cvp_env_te(spec[idx, , drop = FALSE], o)$E
    for (k in seq_along(idx)) MCEP[idx[k], ] <- cvp_hspec2fwcep_raw(Conj(E[k, ]), fs, MCEP_ord)
  }
  hopt <- .hmpd_merge(list(amp_enc_method = 2, amp_log = TRUE, amp_order = 39, pdd_log = TRUE, pdd_order = 12, pdm_log = TRUE, pdm_order = 24))
  hf <- .hmpd_analysis_features(frames, fs, hopt, rand)
  tt <- (grid - 1) / fs
  HMPDM <- cvp_irregsampling2uniformsampling(hf$f0s[, 1], hf$PDM, tt, cvp_unwrap, cvp_wrap, "linear", 0)
  HMPDD <- cvp_irregsampling2uniformsampling(hf$f0s[, 1], hf$PDD, tt, NULL, NULL, "linear", 0)
  features <- cbind(F0, VUV, at(vq$NAQ), at(vq$QOQ), at(vq$H1H2), at(vq$PSP), MDQi, PSi, at(rds, 2), at(rds, 3), creak,
                    .interp_rows(MCEP, length(x), grid), HMPDM, HMPDD)
  features[is.na(features)] <- 0
  dimnames(features) <- list(NULL, .cfe_names)
  list(features = features, time = grid)
}

#' COVAREP feature extraction for a signal
#'
#' The features of COVAREP's `COVAREP_feature_extraction` at a regular time step: F0 and voicing (SRH), the
#' voice quality parameters NAQ, QOQ, H1H2, PSP (IAIF with SEDREAMS closure instants), MDQ, peak slope, Rd and its
#' confidence (`cvp_rd_msp`), the creak probability, 25 mel cepstral coefficients of the true envelope and the
#' HMPD phase features (25 log-scale phase means, 13 phase deviations). The script reads every wav file of a
#' directory and saves a .mat file; this takes a signal. Random phases in the HMPD features use R's generator.
#' @param x Mono signal (vector, at least about 0.5 s of speech).
#' @param fs Sampling rate in Hz.
#' @param sample_rate Time step in seconds (default 0.01).
#' @return A list with `features` (matrix with named columns, NaN replaced by 0) and `time`, the 1-based sample
#'   numbers of its rows.
#' @export
cvp_covarep_feature_extraction <- function(x, fs, sample_rate = 0.01) .covarep_feature_extraction(x, fs, sample_rate, stats::runif)
