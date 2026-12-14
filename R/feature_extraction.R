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
#'
#' Based on \insertCite{Degottex2014;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param x Signal (vector).
#' @param fs Sampling rate in Hz.
#' @param sample_rate Step of the output in seconds (default 0.01).
#' @return A list with `formants` (one row per output time, NaN replaced by 0, as COVAREP saves them),
#'   `vowelSpace` and `time` (the sample indices, 1-based, of the output rows).
#' @family whole-signal feature extraction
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
#'
#' Based on \insertCite{Degottex2014;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param x Mono signal (vector, at least about 0.5 s of speech).
#' @param fs Sampling rate in Hz.
#' @param sample_rate Time step in seconds (default 0.01).
#' @return A list with `features` (matrix with named columns, NaN replaced by 0) and `time`, the 1-based sample
#'   numbers of its rows.
#' @family whole-signal feature extraction
#' @export
cvp_covarep_feature_extraction <- function(x, fs, sample_rate = 0.01) .covarep_feature_extraction(x, fs, sample_rate, stats::runif)

.cffe_features <- c("f0", "VUV", "NAQ", "QOQ", "H1H2", "PSP", "MDQ", "HRF", "peakSlope", "Rd", "Rd_conf", "MCEP", "HMPDM", "HMPDD",
                    "vowelSpace", "F", "VAD")

.covarep_feature_formant_extraction <- function(x, fs, options, rand) {
  fn <- "COVAREP_feature_formant_extraction_perfile"
  fs <- .rate(fs, fn)
  # COVAREP quirk: the line setting the F0max default lacks its `end`, so with options.F0max given the rest of the
  # function (everything) is skipped and the output is never assigned
  if ("F0max" %in% names(options)) .fail(fn, "options$F0max cannot be set (a missing `end` in COVAREP skips the whole function body and no result is returned)")
  o <- utils::modifyList(list(feature_fs = 0.01, gender = 0, features = .cffe_features, start = 0, stop = -1, mcep_order = 24,
                              hmpdm_order = 24, hmpdd_order = 12, channel = 1, F0min = 50, F0max = 500, hpfilt = 1, d = 0.99,
                              LP_winLen = 0.025, LP_winShift = 0.005), as.list(options))
  if (!o$gender %in% 0:2) .fail(fn, "not a valid gender argument")
  if (!all(o$features %in% .cffe_features)) .fail(fn, "possible features are: ", paste(.cffe_features, collapse = " "))
  sopt <- list(fharmonic = TRUE, use_ls = FALSE, dftlen = 4096, frames_keepspec = TRUE)
  if (!is.null(options$fharmonic)) sopt$fharmonic <- options$fharmonic
  if (!is.null(options$use_ls)) sopt$use_ls <- options$use_ls
  if (!is.null(options$dftlen)) sopt$dftlen <- options$dftlen
  if (!is.null(options$frames_keepspec)) sopt$dftlen <- options$frames_keepspec   # as the .m: sets dftlen
  if (is.matrix(x)) x <- x[, o$channel]
  x <- .signal(x, fn, "x")
  start_index <- .mround(fs * o$start + 1)
  o$start <- (start_index - 1) / fs
  stop_index <- if (o$stop < 0) length(x) else .mround(fs * o$stop)
  stop_index <- min(stop_index, length(x))
  x <- x[start_index:stop_index]
  x <- cvp_polarity_reskew(x, fs) * x
  ft <- o$features
  has <- function(v) any(ft %in% v)
  if (has(c("f0", "VUV", "vowelSpace", "Rd", "MCEP", "HMPDM", "HMPDD", "NAQ", "QOQ", "H1H2", "PSP", "MDQ", "HRF"))) {
    srh <- cvp_pitch_srh(x, fs, o$F0min, o$F0max, o$feature_fs * 1000)
    srh_f0 <- srh$F0s; srh_vuv <- srh$VUVDecisions; srh_time <- srh$time
    srh_f0[srh_f0 <= o$F0min] <- o$F0min
  }
  if (has(c("NAQ", "QOQ", "H1H2", "PSP", "MDQ", "HRF"))) {
    F0med <- stats::median(srh_f0[srh_f0 > o$F0min & srh_f0 < o$F0max & srh_vuv == 1])
    gci <- .mround(cvp_gci_sedreams(x, fs, F0med, 1)$gci * fs)
    gci <- gci[!(gci < 1 | is.na(gci) | is.infinite(gci))]
    VUV_int <- cvp_interp1(.mround(srh_time * fs), srh_vuv, as.double(seq_along(x)), "linear")
    VUV_int[is.na(VUV_int)] <- 0
    gci <- gci[!(VUV_int[gci] < 0.5)]
    gci <- sort(unique(gci))
    p_gl <- 2 * .mround(fs / 4000); p_vt <- 2 * .mround(fs / 2000) + 4
    ia <- cvp_iaif_gci(x, fs, gci / fs, p_vt, p_gl, o$d, o$hpfilt)
    res <- cvp_lpcresidual(x, o$LP_winLen * fs, o$LP_winShift * fs, fs / 1000 + 2)$res
  }
  if (has(c("NAQ", "QOQ", "H1H2", "PSP", "HRF"))) vq <- cvp_get_vq_params(ia$g, ia$gd, fs, gci / fs)
  if ("MDQ" %in% ft) MDQ <- cvp_mdq(res, fs, gci / fs)
  if ("peakSlope" %in% ft) PS <- cvp_peakslope(x, fs)
  if (has(c("Rd", "MCEP", "HMPDM", "HMPDD")))
    frames <- cvp_sin_analysis(x, fs, cbind(srh_time, srh_f0), sopt)$frames
  if ("Rd" %in% ft) rds <- cvp_rd_msp(frames, fs)
  if ("MCEP" %in% ft) {
    M <- length(frames)
    MCEP <- matrix(0, M, o$mcep_order + 1)
    TE <- .mround(0.5 * fs / vapply(frames, function(f) f$f0, 0))
    spec <- matrix(cvp_hspec2spec_raw(do.call(rbind, lapply(frames, function(f) as.complex(f$S))), TRUE), M)
    for (ord in sort(unique(TE))) {
      idx <- which(TE == ord)
      E <- cvp_env_te(spec[idx, , drop = FALSE], ord)$E
      for (k in seq_along(idx)) MCEP[idx[k], ] <- cvp_hspec2fwcep_raw(Conj(E[k, ]), fs, o$mcep_order)
    }
  }
  if (has(c("HMPDM", "HMPDD"))) {
    hopt <- .hmpd_merge(list(amp_enc_method = 2, amp_log = TRUE, pdd_log = TRUE, pdm_log = TRUE, amp_order = 39,
                             pdd_order = o$hmpdd_order, pdm_order = o$hmpdm_order))
    hf <- .hmpd_analysis_features(frames, fs, hopt, rand)
  }
  if ("VAD" %in% ft) { vd <- cvp_vad_drugman(x, fs); VAD <- vd$Outs_Final; VAD_time <- vd$t }
  if (has(c("F", "vowelSpace"))) fp <- cvp_formant_cgdzp(x, fs, 30, o$feature_fs * 1000)$formantPeaks
  if ("vowelSpace" %in% ft) {
    formant_time <- seq(1, length(x), length.out = nrow(fp))
    vi <- cvp_interp1(.mround(srh_time * fs), srh_vuv, formant_time, "linear") > 0.5
    vi[is.na(vi)] <- FALSE
    vowelSpace <- cvp_get_vowel_space(fp[vi, 1:2, drop = FALSE], gender = o$gender)$ratio
  }
  grid <- .colon(o$feature_fs / 2 * fs, o$feature_fs * fs, length(x))
  out <- data.frame(time = grid / fs)
  at <- function(time, signal) { signal <- as.matrix(signal); vapply(seq_len(ncol(signal)), function(j) cvp_interp1(time, signal[, j], grid, "linear"), numeric(length(grid))) }
  add <- function(sig, names) {
    sig <- matrix(sig, nrow = length(grid))
    sig[is.na(sig)] <- 0
    v <- match("VUV", names)
    if (!is.na(v)) sig[, v] <- as.numeric(sig[, v] > 0.5)
    colnames(sig) <- names
    assign("out", cbind(out, as.data.frame(sig, check.names = FALSE)), envir = parent.frame())
  }
  for (feature in ft) {
    if (any(startsWith(names(out), feature))) next
    if (feature %in% c("f0", "VUV")) {
      tm <- .mround(srh_time * fs); sig <- NULL; nm <- character(0)
      if ("f0" %in% ft) { sig <- cbind(sig, srh_f0); nm <- c(nm, "f0") }
      if ("VUV" %in% ft) { sig <- cbind(sig, srh_vuv); nm <- c(nm, "VUV") }
      add(at(tm, sig), nm)
    } else if (feature %in% c("HMPDM", "HMPDD")) {
      tt <- (grid - 1) / fs; sig <- NULL; nm <- character(0)
      if ("HMPDM" %in% ft) { sig <- cbind(sig, cvp_irregsampling2uniformsampling(hf$f0s[, 1], hf$PDM, tt, cvp_unwrap, cvp_wrap, "linear", 0)); nm <- c(nm, paste0("HMPDM_", 0:o$hmpdm_order)) }
      if ("HMPDD" %in% ft) { sig <- cbind(sig, cvp_irregsampling2uniformsampling(hf$f0s[, 1], hf$PDD, tt, NULL, NULL, "linear", 0)); nm <- c(nm, paste0("HMPDD_", 0:o$hmpdd_order)) }
      add(sig, nm)
    } else if (feature %in% c("NAQ", "QOQ", "H1H2", "PSP", "HRF")) {
      tm <- vq$NAQ[, 1] * fs; sig <- NULL; nm <- character(0)
      for (k in c("NAQ", "QOQ", "H1H2", "PSP", "HRF")) if (k %in% ft) { sig <- cbind(sig, vq[[k]][, 2]); nm <- c(nm, k) }
      add(at(tm, sig), nm)
    } else if (feature == "Rd") add(at(rds[, 1] * fs, rds[, 2:3]), c("Rd", "Rd_conf"))
    else if (feature == "MDQ") add(at(MDQ[, 1] * fs, MDQ[, 2]), "MDQ")
    else if (feature == "peakSlope") add(at(PS[, 1] * fs, PS[, 2]), "peakSlope")
    else if (feature == "MCEP") add(at(seq(1, length(x), length.out = nrow(MCEP)), MCEP), paste0("MCEP_", 0:o$mcep_order))
    else if (feature == "VAD") add(at(VAD_time * fs, VAD), "VAD")
    else if (feature == "F") add(at(seq(1, length(x), length.out = nrow(fp)), fp), paste0("F", seq_len(ncol(fp))))
    else if (feature == "vowelSpace") add(rep(vowelSpace, length(grid)), "vowelSpace")
  }
  out$time <- out$time + o$start
  out
}

#' COVAREP features and formants of a signal (per-file function)
#'
#' The selected features of COVAREP's `COVAREP_feature_formant_extraction_perfile` on a regular time grid
#' `(feature_fs/2*fs):(feature_fs*fs):length(x)`: f0, VUV, NAQ, QOQ, H1H2, PSP, MDQ, HRF, peakSlope, Rd and Rd_conf, MCEP,
#' HMPDM, HMPDD, the vowel space, the formants F1-F5 and the VAD probability. The MATLAB function reads an audio
#' file and writes a .mat and/or .csv file; this takes a signal and returns the table. Phase features use R's
#' generator. `options$F0max` cannot be given: in COVAREP the line setting its default lacks an `end`, so with
#' `F0max` the whole function body is skipped (and MATLAB returns nothing); the port errors.
#'
#' Based on \insertCite{Degottex2014;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param x Signal (vector, or a matrix with `options$channel` selecting the column).
#' @param fs Sampling rate in Hz.
#' @param options List overriding `feature_fs = 0.01`, `gender = 0` (0, 1, 2), `features` (a subset of
#'   `f0, VUV, NAQ, QOQ, H1H2, PSP, MDQ, HRF, peakSlope, Rd, MCEP, HMPDM, HMPDD, vowelSpace, F, VAD`), `start = 0`, `stop = -1`
#'   (seconds), `mcep_order = 24`, `hmpdm_order = 24`, `hmpdd_order = 12`, `channel = 1`, `F0min = 50`, `hpfilt = 1`,
#'   `d = 0.99`, `LP_winLen = 0.025`, `LP_winShift = 0.005`, `fharmonic`, `use_ls`, `dftlen`. (`frames_keepspec` sets
#'   `dftlen`, as in COVAREP.) The `save_mat`/`save_csv` options are not used.
#' @return A data frame with `time` (seconds, plus `start`) and one column per feature.
#' @family whole-signal feature extraction
#' @export
cvp_covarep_feature_formant_extraction_perfile <- function(x, fs, options = list()) .covarep_feature_formant_extraction(x, fs, as.list(options), stats::runif)
