# Helpers of COVAREP's HMPD vocoder (plan M5): the private functions of vocoder/hmpd.

#' Fill the zero (unvoiced) parts of an f0 curve
#'
#' Interpolates log2 f0 linearly over the nonzero values (NaN outside their range), then fills the
#' remaining NaN with the nearest value.
#' @param f0sin Matrix with times in column 1 and f0 in column 2.
#' @return Matrix of the same shape.
#' @family HMPD vocoder
#' @keywords internal
#' @export
cvp_fillf0 <- function(f0sin) {
  fn <- "fillf0"
  if (!is.numeric(f0sin) || length(dim(f0sin)) != 2 || ncol(f0sin) < 2) .fail(fn, "f0sin must be a numeric matrix with two columns")
  out <- f0sin
  idx <- which(f0sin[, 2] != 0)
  if (length(idx) == 1) out[, 2] <- f0sin[idx, 2]
  else if (length(idx) > 1) out[, 2] <- 2^cvp_interp1(f0sin[idx, 1], log2(f0sin[idx, 2]), f0sin[, 1], "linear", extrap = FALSE, fill = NaN)
  out[, 2] <- cvp_interp1_fixnan(out[, 2])
  out
}

#' Linear-to-logarithmic harmonic index map
#'
#' Harmonics up to `Hb` keep their index; above, the index follows a quadratic Bezier curve (control
#' points `(Hb, Hb)`, `(order, order)`, `(Hmax, order)`) that compresses `Hmax` harmonics into `order` bins.
#' @param Hb Number of harmonics kept linear.
#' @param Hmax Number of harmonics.
#' @param order Number of log-scale bins.
#' @return Vector of length `Hmax` with the (fractional) log-scale index of each harmonic.
#' @family HMPD vocoder
#' @keywords internal
#' @export
cvp_hlin2hlog <- function(Hb, Hmax, order) {
  fn <- "hlin2hlog"
  Hb <- .number(Hb, fn, "Hb"); Hmax <- .number(Hmax, fn, "Hmax"); order <- .number(order, fn, "order")
  hsl <- seq_len(Hmax)
  p <- rbind(c(Hb, Hb), c(order, order), c(Hmax, order))
  tt <- seq(0, 1, by = 0.01)[1:101]
  val <- matrix(0, length(tt), 2)
  for (j in seq_along(tt)) {
    X <- Y <- matrix(0, 3, 3)
    X[, 1] <- p[, 1]; Y[, 1] <- p[, 2]
    for (i in 2:3) {
      X[i:3, i] <- (1 - tt[j]) * X[(i - 1):2, i - 1] + tt[j] * X[i:3, i - 1]
      Y[i:3, i] <- (1 - tt[j]) * Y[(i - 1):2, i - 1] + tt[j] * Y[i:3, i - 1]
    }
    val[j, ] <- c(X[3, 3], Y[3, 3])
  }
  if (Hb + 1 <= Hmax) hsl[(Hb + 1):Hmax] <- cvp_interp1(val[, 1], val[, 2], as.double((Hb + 1):Hmax), "linear")
  hsl
}

.philin2philog <- function(philin, hsl, order, rand) {
  hsl <- .mround(hsl[seq_len(min(length(hsl), length(philin)))])
  philin <- philin[seq_along(hsl)]    # a shorter logical index must not recycle
  philog <- rep(NaN, order)
  for (h in seq_len(order)) {
    idx <- hsl == h
    philog[h] <- if (any(idx)) Arg(mean(exp(1i * philin[idx]))) else NaN
  }
  nan <- which(is.na(philog))
  if (length(nan)) philog[nan] <- cvp_wrap(2 * pi * rand(length(nan)))
  philog
}

#' Phase on a linear harmonic scale to a logarithmic one
#'
#' Averages (circular mean) the phases of the harmonics that fall in each log-scale bin; empty bins get
#' random phases (R's generator).
#' @param philin Phases per harmonic.
#' @param Hb Either the index map from `cvp_hlin2hlog` (then leave `Hmax` and `order` out), or `Hb` as there.
#' @param Hmax,order As in `cvp_hlin2hlog`.
#' @return Phases on the log scale, `order` values.
#' @family HMPD vocoder
#' @keywords internal
#' @export
cvp_philin2philog <- function(philin, Hb, Hmax = NULL, order = NULL) {
  fn <- "philin2philog"
  philin <- .signal(philin, fn, "philin")
  if (is.null(Hmax)) { hsl <- .signal(Hb, fn, "Hb"); order <- hsl[length(hsl)]; Hmax <- length(hsl) }
  else { hsl <- cvp_hlin2hlog(Hb, Hmax, order) }
  if (is.na(order) || order < 1) .fail(fn, "order must be at least 1")
  .philin2philog(philin, hsl, order, stats::runif)
}

#' Smoothed, mean and deviation of the phase distortion
#'
#' `cvp_hmpd_phase_smooth` median-filters and Hann-smooths the cosine and sine of the phase along time (columns
#' are harmonics); `cvp_hmpd_phase_mean` takes the circular mean over a rectangular window of
#' `round(nbat/2)*2+1` frames; `cvp_hmpd_phase_deviation` the circular standard deviation
#' `sqrt(-2 log R)` (0 where `R >= 1`).
#' @param PD Matrix of phases (rows time, columns harmonics) or a vector.
#' @param nbat Number of analysis instants per period.
#' @return Matrix (or vector) like `PD`.
#' @name hmpd_phase_stats
NULL

#' @rdname hmpd_phase_stats
#' @export
 cvp_hmpd_phase_smooth <- function(PD, nbat) {
   fn <- "hmpd_phase_smooth"
   if (!is.numeric(PD)) .fail(fn, "PD must be numeric")
   nbat <- .number(nbat, fn, "nbat")
   if (!is.finite(nbat)) .fail(fn, "nbat must be finite")
   winlen <- .mround(nbat / 2) * 2 + 1
  w <- cvp_hann(winlen); w <- w / sum(w)
  m <- as.matrix(PD)
  c1 <- cvp_filtfilt(w, 1, matrix(cvp_medfilt1(cos(m), winlen), nrow(m)))
  s1 <- cvp_filtfilt(w, 1, matrix(cvp_medfilt1(sin(m), winlen), nrow(m)))
  .like(matrix(atan2(s1, c1), nrow(m)), PD)
}

#' @rdname hmpd_phase_stats
#' @export
 cvp_hmpd_phase_mean <- function(PD, nbat) {
   fn <- "hmpd_phase_mean"
   if (!is.numeric(PD)) .fail(fn, "PD must be numeric")
   nbat <- .number(nbat, fn, "nbat")
   if (!is.finite(nbat)) .fail(fn, "nbat must be finite")
   winlen <- .mround(nbat / 2) * 2 + 1
  w <- rep(1, winlen) / winlen
  m <- as.matrix(PD)
  .like(matrix(atan2(matrix(cvp_filtfilt(w, 1, sin(m)), nrow(m)), matrix(cvp_filtfilt(w, 1, cos(m)), nrow(m))), nrow(m)), PD)
}

#' @rdname hmpd_phase_stats
#' @export
 cvp_hmpd_phase_deviation <- function(PD, nbat) {
   fn <- "hmpd_phase_deviation"
   if (!is.numeric(PD)) .fail(fn, "PD must be numeric")
   nbat <- .number(nbat, fn, "nbat")
   if (!is.finite(nbat)) .fail(fn, "nbat must be finite")
   winlen <- .mround(nbat / 2) * 2 + 1
  w <- rep(1, winlen) / winlen
  m <- as.matrix(PD)
  z <- Mod(complex(real = matrix(cvp_filtfilt(w, 1, cos(m)), nrow(m)), imaginary = matrix(cvp_filtfilt(w, 1, sin(m)), nrow(m))))
  out <- matrix(0, nrow(m), ncol(m))
  i <- which(z < 1)
  out[i] <- sqrt(-2 * log(z[i]))
  .like(out, PD)
}

#' Cap the phase deviation of outliers
#'
#' Values above `thr` are set to 2 (a nearly uniform phase).
#' @param PDD Numeric array.
#' @param thr Threshold (`Inf` leaves `PDD` unchanged).
#' @return Array like `PDD`.
#' @family HMPD vocoder
#' @export
cvp_hmpd_phase_pdd_correction <- function(PDD, thr) {
  if (!is.numeric(PDD)) .fail("hmpd_phase_pdd_correction", "PDD must be numeric")
  thr <- .number(thr, "hmpd_phase_pdd_correction", "thr")
  if (thr == Inf) return(PDD)
  PDD[which(PDD > thr)] <- 2
  PDD
}

.mel_only <- function(logfn, name) {
  if (!is.null(logfn) && !identical(logfn, "frq2mel")) .fail(name, "only the mel scale (amp_logfn = \"frq2mel\" or NULL) is supported")
}

#' HMPD amplitude envelope estimation
#'
#' For each frame interpolates the log harmonic amplitudes (`cvp_env_interp`, NaN outside the range,
#' replaced by `amp_def` dB), optionally normalises by `sqrt(f0)`, and (with `pd_vtf_rm`) removes the
#' minimum-phase vocal tract phase from the harmonic phases (kept as a sixth row of `sins`).
#' @param frames List of frames with `f0` and a 5-row `sins` (DC first), from `cvp_sin_analysis`.
#' @param fs Sampling rate in Hz.
#' @param opt List with `dftlen`, `amp_def`, `amp_f0norm` and `pd_vtf_rm`.
#' @return A list with the envelopes `AE` (one row per frame, `dftlen/2 + 1` bins), the updated `frames`.
#' @family HMPD vocoder
#' @export
cvp_hmpd_amplitude_envelope_estimate <- function(frames, fs, opt) {
  fn <- "hmpd_amplitude_envelope_estimate"
  fs <- .rate(fs, fn)
  need <- c("dftlen", "amp_def", "amp_f0norm", "pd_vtf_rm")
  if (!is.list(opt) || !all(need %in% names(opt))) .fail(fn, "opt needs ", paste(need, collapse = ", "))
  if (!is.list(frames) || !length(frames)) .fail(fn, "frames must be a non-empty list")
  half <- opt$dftlen / 2 + 1
  AE <- matrix(0, length(frames), half)
  F <- fs * (0:(opt$dftlen / 2)) / opt$dftlen
  for (n in seq_along(frames)) {
    sins <- frames[[n]]$sins
    E <- as.vector(cvp_env_interp(sins[1:2, -1, drop = FALSE], fs, opt$dftlen, TRUE, "linear"))
    E[is.na(E)] <- 10^(opt$amp_def / 20)
    if (opt$amp_f0norm) E <- E / sqrt(frames[[n]]$f0)
    AE[n, ] <- Mod(E)
    if (opt$pd_vtf_rm) {
      lE <- cvp_hspec2minphaseloghspec(E)
      vtfp <- cvp_interp1(F, Im(lE), sins[1, ], "linear", extrap = FALSE, fill = 0)
      sins[3, ] <- cvp_wrap(sins[3, ] - vtfp)
      frames[[n]]$sins <- rbind(sins, vtfp)
    }
  }
  list(AE = AE, frames = frames)
}

.hmpd_features_compress <- function(AE, PDM, PDD, fs, opt, rand) {
  fn <- "hmpd_features_compress"
  if (opt$amp_enc_method == 1) AEC <- AE
  else {
    AEC <- matrix(0, nrow(AE), 1 + opt$amp_order)
    if (opt$amp_enc_method == 2 && nrow(AE)) {
      if (!isTRUE(opt$amp_log)) .fail(fn, "linear cepstral coefficients need spec2rcc, which COVAREP does not contain")
      .mel_only(opt$amp_logfn, fn)
      AEC <- t(cvp_hspec2fwcep_raw(t(AE) + 0i, fs, opt$amp_order, .threads()))
    }
  }
  if (!isTRUE(opt$pdm_log)) PDMC <- PDM
  else {
    PDMC <- matrix(0, nrow(PDM), 1 + opt$pdm_order)
    hsl <- cvp_hlin2hlog(opt$pdm_log_hb, opt$dftlen / 2, 1 + opt$pdm_order)
    ord <- hsl[length(hsl)]
    for (n in seq_len(nrow(PDM))) PDMC[n, ] <- .philin2philog(PDM[n, ], hsl, ord, rand)
  }
  if (!isTRUE(opt$pdd_log)) PDDC <- PDD
  else {
    X <- PDD
    X[, 1] <- X[, 2]
    X[X == 0] <- 0.001
    PDDC <- t(cvp_hspec2fwcep_raw(t(X) + 0i, fs, opt$pdd_order, .threads()))
  }
  list(AE = AEC, PDM = PDMC, PDD = PDDC)
}

#' Compress HMPD features
#'
#' Cepstral (mel) coding of the amplitude envelope (`amp_enc_method = 2` with `amp_log`), log-scale
#' averaging of the phase mean (`pdm_log`) and mel-cepstral coding of the phase deviation (`pdd_log`).
#' The linear-cepstrum amplitude coding needs `spec2rcc`, which COVAREP lacks (MATLAB fails; the port errors).
#' @param AE,PDM,PDD Feature matrices, one frame per row.
#' @param fs Sampling rate in Hz.
#' @param opt List with `amp_enc_method`, `amp_log`, `amp_order`, `pdm_log`, `pdm_log_hb`, `pdm_order`,
#'   `pdd_log`, `pdd_order`, `dftlen`.
#' @return A list with the compressed `AE`, `PDM`, `PDD`.
#' @family HMPD vocoder
#' @export
cvp_hmpd_features_compress <- function(AE, PDM, PDD, fs, opt) {
  fs <- .rate(fs, "hmpd_features_compress")
  .hmpd_features_compress(as.matrix(AE), as.matrix(PDM), as.matrix(PDD), fs, opt, stats::runif)
}

#' Decompress the HMPD amplitude to harmonic log amplitudes and phases
#'
#' @param AE Encoded amplitude, one frame per row.
#' @param f0s Matrix of times and (filled) f0.
#' @param fs Sampling rate in Hz.
#' @param opt List with `defdbamp` and `enc` (a list with `dftlen`, `amp_enc_method` 0 harmonic amplitudes,
#'   1 envelope; `amp_f0norm`). Method 2 (cepstral) fails in COVAREP and is an error here.
#' @return A list with the log amplitudes `AH` and the minimum-phase phases `APH` (columns: DC and harmonics).
#' @family HMPD vocoder
#' @export
cvp_hmpd_amplitude_decompress <- function(AE, f0s, fs, opt) {
  fn <- "hmpd_amplitude_decompress"
  fs <- .rate(fs, fn)
  AE <- as.matrix(AE)
  enc <- opt$enc
  if (is.null(enc) || is.null(opt$defdbamp)) .fail(fn, "opt needs defdbamp and enc")
  Hmax <- ceiling(0.5 * fs / min(f0s[, 2]))
  defamp <- log(10^(opt$defdbamp / 20))
  AH <- matrix(defamp, nrow(f0s), 1 + Hmax)
  APH <- matrix(0, nrow(f0s), 1 + Hmax)
  F <- fs * (0:(enc$dftlen / 2)) / enc$dftlen
  for (n in seq_len(nrow(f0s))) {
    fks <- f0s[n, 2] * (0:floor(0.5 * fs / f0s[n, 2]))
    if (enc$amp_enc_method == 0) { AH[n, ] <- AE[n, ]; next }
    E <- if (enc$amp_enc_method == 1) AE[n, ]
         else .fail(fn, "cepstral amplitude decoding fails in COVAREP (fwcep2hspec needs a column, hmpd_amplitude_decompress passes a row; cc2hspec does not exist)")
    lE <- cvp_hspec2minphaseloghspec(E)
    if (isTRUE(enc$amp_f0norm)) lE <- lE + log(sqrt(f0s[n, 2]))
    k <- seq_along(fks)
    AH[n, k] <- cvp_interp1(F, Re(lE), fks, "linear", extrap = FALSE, fill = defamp)
    APH[n, k] <- cvp_interp1(F, Im(lE), fks, "linear", extrap = FALSE, fill = 0)
  }
  list(AH = AH, APH = APH)
}

.hmpd_phase_decompress <- function(PDM, PDD, f0s, fs, opt, rand) {
  fn <- "hmpd_phase_decompress"
  enc <- opt$enc
  Hmax <- ceiling(0.5 * fs / min(f0s[, 2]))
  RPS <- matrix(0, nrow(f0s), 1 + Hmax)
  for (n in seq_len(nrow(f0s))) {
    fks <- f0s[n, 2] * seq_len(floor(0.5 * fs / f0s[n, 2]))
    if (is.null(PDM)) a <- numeric(enc$dftlen)
    else {
      if (isTRUE(enc$pdm_log)) .fail(fn, "compressed PDM is not supported for synthesis")
      F <- fs * (0:(enc$dftlen / 2)) / enc$dftlen
      a <- cvp_wrap(cvp_interp1(F, cvp_unwrap(PDM[n, ]), fks, "linear"))
    }
    if (is.null(PDD)) hmin <- ncol(RPS)
    else {
      if (isTRUE(enc$pdd_log)) .fail(fn, "compressed PDD decoding fails in COVAREP (fwcep2hspec needs a column, a row is passed)")
      PDDv <- PDD[n, ]
      F <- fs * (0:(length(PDDv) - 1)) / (2 * (length(PDDv) - 1))
      PDDv <- pmax(PDDv, 1e-100)
      av <- exp(cvp_interp1(F, log(PDDv), fks, "linear"))
      av <- cvp_hmpd_phase_pdd_correction(av, opt$pdv_corrthresh)
      hmin <- min(length(a), length(av), ncol(RPS))
      if (hmin > 0) {
        unit <- cvp_wrappednormrnd_raw(0, 1, hmin, TRUE, rand(hmin))
        a[1:hmin] <- a[1:hmin] + cvp_wrap(av[1:hmin] * unit)
      }
      if (length(a) > hmin) a[(hmin + 1):length(a)] <- a[(hmin + 1):length(a)] + rand(length(a) - hmin)
    }
    a <- cvp_wrap(a)
    rp <- c(0, cvp_wrap(cumsum(a)))
    rp <- rp[-length(rp)]
    if (hmin > 0) RPS[n, 1:hmin] <- rp[1:hmin]
    if (hmin < ncol(RPS)) RPS[n, (hmin + 1):ncol(RPS)] <- 2 * pi * rand(ncol(RPS) - hmin)
    RPS[n, ] <- cvp_wrap(RPS[n, ])
  }
  RPS
}

#' Decompress the HMPD phase to relative phase shifts
#'
#' Rebuilds the relative phase shift of the harmonics of each frame from the phase mean `PDM` and phase
#' deviation `PDD` (random wrapped normal phase with the deviation as spread, then a cumulative sum); harmonics
#' beyond the features get random phase. Uses R's generator.
#' @param PDM,PDD Phase mean and deviation per frame (rows), or `NULL`.
#' @param f0s Matrix of times and f0.
#' @param fs Sampling rate in Hz.
#' @param opt List with `pdv_corrthresh` and `enc` (`dftlen`, `pdm_log`, `pdd_log`; `pdd_log = TRUE` fails in COVAREP and is an error here).
#' @return Matrix of phases, one row per frame, DC plus harmonics.
#' @family HMPD vocoder
#' @export
cvp_hmpd_phase_decompress <- function(PDM, PDD, f0s, fs, opt) {
  fs <- .rate(fs, "hmpd_phase_decompress")
  if (!is.null(PDM)) PDM <- as.matrix(PDM)
  if (!is.null(PDD)) PDD <- as.matrix(PDD)
  .hmpd_phase_decompress(PDM, PDD, f0s, fs, opt, stats::runif)
}

#' Default options of the HMPD vocoder
#'
#' The options of `cvp_hmpd_analysis` (the analysis is also the encoder description `enc` of the synthesis).
#' @return A list. `sin` holds the options passed to `cvp_sin_analysis` (least-squares, adaptive harmonic).
#' @family HMPD vocoder
#' @export
cvp_hmpd_options <- function() list(
  f0min = 60, f0max = 440, f0refine = FALSE, highpass = NULL,
  sin = list(use_ls = TRUE, fharmonic = TRUE, fadapted = TRUE),
  sin_nbat = 4, dftlen = 1024, regularstepsize = 0.005,
  amp_enc_method = 1, amp_f0norm = TRUE, amp_log = FALSE, amp_order = 512, amp_logfn = "frq2mel", amp_def = -300,
  pd_vtf_rm = TRUE, dc_phase = 0, polarity_inv = FALSE,
  pdm_nbper = 6, pdm_log = FALSE, pdm_log_hb = 8, pdm_order = 512,
  pdd_nbper = 2, pdd_log = FALSE, pdd_order = 512, usemex = FALSE)

.hmpd_merge <- function(opt) {
  d <- cvp_hmpd_options()
  o <- utils::modifyList(d, opt[setdiff(names(opt), "sin")])
  if ("highpass" %in% names(opt) && is.null(opt$highpass)) o["highpass"] <- list(NULL)
  o$sin <- utils::modifyList(d$sin, as.list(opt$sin))
  o
}

.hmpd_analysis_harmonic <- function(wav, fs, f0s, o, fn) {
  if (!is.null(f0s)) {
    f0s <- as.matrix(f0s)
    if (ncol(f0s) < 2) .fail(fn, "f0s needs times and f0 in two columns")
    f0s <- cvp_fillf0(f0s[, 1:2, drop = FALSE])
  } else {
    p <- cvp_pitch_srh(wav, fs, o$f0min, o$f0max, 5)
    f0s <- cbind(p$time, p$F0s)
    if (!any(p$VUVDecisions == 1)) warning(fn, ": no voiced segment detected in this signal; you might have to adapt the f0 range", call. = FALSE)
    else {
      f0s[p$VUVDecisions == 0, 2] <- 0
      f0s <- cvp_fillf0(f0s)
    }
    if (isTRUE(o$f0refine)) f0s <- cvp_ahm_air_analysis2(wav, fs, f0s, list(do_final_ahm_step = FALSE))$f0sout
  }
  if (!is.null(o$highpass)) .fail(fn, "highpass needs ellip, which is not ported")
  hrts <- as.vector(cvp_gen_analysis_times(wav, fs, 0, TRUE, 2, f0s, o$sin_nbat))
  f0shr <- cvp_interp1td(f0s, hrts)
  list(frames = cvp_sin_analysis(wav, fs, f0shr, o$sin)$frames, f0s = f0s)
}

.hmpd_analysis_features <- function(frames, fs, o, rand) {
  irregf0s <- cbind(vapply(frames, function(x) x$t, 0), vapply(frames, function(x) x$f0, 0))
  ae <- cvp_hmpd_amplitude_envelope_estimate(frames, fs, o)
  AE <- ae$AE; frames <- ae$frames
  ro <- list(pd_method = 1, pd_vtf_rm = FALSE, harm2freq = TRUE, dc_phase = if (is.null(o$dc_phase)) NA else o$dc_phase,
             polarity_inv = o$polarity_inv, dftlen = o$dftlen)
  PE <- .phase_rpspd(frames, fs, ro, rand)$PE
  PDM <- cvp_hmpd_phase_mean(PE, o$pdm_nbper * o$sin_nbat)
  PEtrend <- cvp_hmpd_phase_smooth(PE, o$pdd_nbper * o$sin_nbat)
  PE <- PE - PEtrend
  PDD <- cvp_hmpd_phase_deviation(PE, o$pdd_nbper * o$sin_nbat)
  cmp <- .hmpd_features_compress(AE, PDM, PDD, fs, o, rand)
  tt <- irregf0s[, 1]
  uT <- .colon(0, o$regularstepsize, tt[length(tt)])
  uf0s <- exp(cvp_interp1(tt, log(irregf0s[, 2]), uT, "linear", extrap = FALSE, fill = NaN))
  ok <- !is.na(uf0s)
  uT <- uT[ok]
  list(f0s = cbind(uT, uf0s[ok]),
       AE = cvp_irregsampling2uniformsampling(tt, cmp$AE, uT, NULL, NULL, "linear", NaN),
       PDM = cvp_irregsampling2uniformsampling(tt, cmp$PDM, uT, cvp_unwrap, cvp_wrap, "linear", 0),
       PDD = cvp_irregsampling2uniformsampling(tt, cmp$PDD, uT, NULL, NULL, "linear", 0))
}

.hmpd_analysis <- function(wav, fs, f0s, opt, rand) {
  fn <- "hmpd_analysis"
  wav <- .signal(wav, fn, "wav"); fs <- .rate(fs, fn)
  o <- .hmpd_merge(as.list(opt))
  if (o$amp_enc_method == 1) o$amp_order <- o$dftlen / 2
  h <- .hmpd_analysis_harmonic(wav, fs, f0s, o, fn)
  r <- .hmpd_analysis_features(h$frames, fs, o, rand)
  r$opt <- o
  r$frames <- h$frames
  r
}

#' HMPD vocoder analysis
#'
#' Harmonic analysis (`cvp_sin_analysis`, adaptive least squares at four instants per period) followed by the
#' features of the Harmonic Model + Phase Distortion vocoder: the amplitude envelope, the phase mean (PDM) and
#' the phase deviation (PDD), resampled on a regular time grid. Without `f0s` the f0 is estimated with
#' `cvp_pitch_srh`. Phase features use R's generator (random phases for missing harmonics). The `highpass`
#' option (needs `ellip`) is not ported.
#'
#' Based on \insertCite{Degottex2014hmpd;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param wav Signal (vector).
#' @param fs Sampling rate in Hz.
#' @param f0s Matrix of times and f0 (zeros for unvoiced), or `NULL` to estimate it.
#' @param opt List overriding `cvp_hmpd_options()`.
#' @return A list: `f0s` (regular times and f0), `AE`, `PDM`, `PDD` (one row per time), `opt`, and the
#'   sinusoidal `frames`.
#' @family HMPD vocoder
#' @export
cvp_hmpd_analysis <- function(wav, fs, f0s = NULL, opt = list()) .hmpd_analysis(wav, fs, f0s, opt, stats::runif)

.hmpd_synthesis <- function(f0s, AE, PDM, PDD, fs, wavlen, opt, rand) {
  fn <- "hmpd_synthesis"
  fs <- .rate(fs, fn)
  o <- utils::modifyList(list(amp_minphasegain = 1, pd_gain = 1, rps_randunvoiced = FALSE, pdv_corrthresh = 0.75, defdbamp = -300), opt[setdiff(names(opt), "enc")])
  o$enc <- .hmpd_merge(as.list(opt$enc))
  f0s <- as.matrix(f0s)
  if (ncol(f0s) < 2 || nrow(f0s) < 2) .fail(fn, "f0s needs times and f0 in two columns and at least two rows")
  wavlen <- if (is.null(wavlen)) .mround(fs * f0s[nrow(f0s), 1]) else .whole(wavlen, fn, "wavlen")
  unvoiced <- f0s[, 2] == 0
  f0s <- cvp_fillf0(f0s)
  ad <- cvp_hmpd_amplitude_decompress(AE, f0s, fs, o)
  AH <- ad$AH; APH <- ad$APH
  Hmax <- ncol(AH) - 1
  RPS <- .hmpd_phase_decompress(PDM, PDD, f0s, fs, o, rand)
  if (o$rps_randunvoiced) {
    idx <- which(unvoiced)
    if (length(idx)) RPS[idx, ] <- matrix(cvp_wrap(2 * pi * rand(length(idx) * ncol(RPS))), length(idx))
  }
  RPS <- matrix(cvp_wrap(o$pd_gain * RPS + o$amp_minphasegain * APH), nrow(RPS))
  deflogamp <- log(10^(o$defdbamp / 20))
  tt <- f0s[, 1]
  f1 <- cvp_interp1_fixnan(cvp_interp1(tt, f0s[, 2], (0:(wavlen - 1)) / fs, "linear"))
  p1 <- cumsum((2 * pi / fs) * f1)
  syn <- numeric(wavlen)
  for (h in seq_len(Hmax)) {
    idxsyn <- which(f1 * h < fs / 2)
    if (!length(idxsyn)) break
    synts <- (idxsyn - 1) / fs
    am <- cvp_interp1(tt, AH[, 1 + h], synts, "linear", extrap = FALSE, fill = deflogamp)
    rpst <- cvp_interp1(tt, cvp_unwrap(RPS[, 1 + h]), synts, "spline", extrap = TRUE)
    syn[idxsyn] <- syn[idxsyn] + 2 * exp(am) * cos(h * p1[idxsyn] + rpst)
  }
  list(syn = syn, opt = o)
}

#' HMPD vocoder synthesis
#'
#' Decodes the amplitude and phase features and sums the harmonics along the interpolated f0 and phase tracks.
#' Random phases (beyond the features, and with `rps_randunvoiced`) use R's generator.
#'
#' Based on \insertCite{Degottex2014hmpd;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param f0s Matrix of times and f0 (0 marks unvoiced frames).
#' @param AE,PDM,PDD Features from `cvp_hmpd_analysis` (`PDM`/`PDD` may be `NULL`).
#' @param fs Sampling rate in Hz.
#' @param wavlen Length of the output in samples (default `round(fs * last time)`).
#' @param opt List with `enc` (the analysis options), `amp_minphasegain = 1`, `pd_gain = 1`,
#'   `rps_randunvoiced = FALSE`, `pdv_corrthresh = 0.75`, `defdbamp = -300`.
#' @return A list with `syn` and `opt`.
#' @family HMPD vocoder
#' @export
cvp_hmpd_synthesis <- function(f0s, AE, PDM, PDD, fs, wavlen = NULL, opt = list()) {
  if (!is.null(PDM)) PDM <- as.matrix(PDM)
  if (!is.null(PDD)) PDD <- as.matrix(PDD)
  .hmpd_synthesis(f0s, as.matrix(AE), PDM, PDD, fs, wavlen, as.list(opt), stats::runif)
}
