# Helpers of COVAREP's HMPD vocoder (plan M5): the private functions of vocoder/hmpd.

#' Fill the zero (unvoiced) parts of an f0 curve
#'
#' Interpolates log2 f0 linearly over the nonzero values (NaN outside their range), then fills the
#' remaining NaN with the nearest value.
#' @param f0sin Matrix with times in column 1 and f0 in column 2.
#' @return Matrix of the same shape.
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
  winlen <- .mround(.number(nbat, fn, "nbat") / 2) * 2 + 1
  w <- rep(1, winlen) / winlen
  m <- as.matrix(PD)
  .like(matrix(atan2(matrix(cvp_filtfilt(w, 1, sin(m)), nrow(m)), matrix(cvp_filtfilt(w, 1, cos(m)), nrow(m))), nrow(m)), PD)
}

#' @rdname hmpd_phase_stats
#' @export
cvp_hmpd_phase_deviation <- function(PD, nbat) {
  fn <- "hmpd_phase_deviation"
  if (!is.numeric(PD)) .fail(fn, "PD must be numeric")
  winlen <- .mround(.number(nbat, fn, "nbat") / 2) * 2 + 1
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
#' @export
cvp_hmpd_phase_pdd_correction <- function(PDD, thr) {
  if (!is.numeric(PDD)) .fail("hmpd_phase_pdd_correction", "PDD must be numeric")
  thr <- .number(thr, "hmpd_phase_pdd_correction", "thr")
  if (thr == Inf) return(PDD)
  PDD[which(PDD > thr)] <- 2
  PDD
}
