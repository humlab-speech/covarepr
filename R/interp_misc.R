# Interpolation helpers of COVAREP's misc/ folder (plan M3.2), on top of cvp_interp1.

#' Linear interpolation of ordered data
#'
#' Single sweep over increasing `x` and `xi` (COVAREP's `interp1ordered`).
#' @param x,y Knots, `x` increasing.
#' @param xi Query points, increasing.
#' @param yid Value outside `[x[1], x[length(x)]]`.
#' @return Interpolated values, one per `xi`.
#' @family interpolation helpers
#' @keywords internal
#' @export
cvp_interp1ordered <- function(x, y, xi, yid) {
  fn <- "interp1ordered"
  cvp_interp1ordered_raw(.signal(x, fn, "x"), .signal(y, fn, "y"), .signal(xi, fn, "xi"), .number(yid, fn, "yid"))
}

#' Interpolate a table of time-stamped values
#'
#' Linear interpolation between the rows of `values` (first column time, other
#' columns values), held constant outside the table. `fn` and `ifn` transform the
#' values before and after interpolating (e.g. `log` and `exp`). The previous/next
#' index and factor outputs of the MATLAB function are not returned.
#' @param values Matrix, time in the first column, increasing.
#' @param t Times.
#' @param fn,ifn Optional transform and its inverse.
#' @return A vector of the interpolated values for one `t`; for several `t` a
#'   matrix with `t` in the first column.
#' @family interpolation helpers
#' @keywords internal
#' @export
cvp_interp1td <- function(values, t, fn = NULL, ifn = NULL) {
  f <- "interp1td"
  if (!is.numeric(values) || length(dim(values)) != 2 || nrow(values) < 1 || ncol(values) < 2) .fail(f, "values must be a numeric matrix with a time column and at least one value column")
  if (!is.numeric(t) || length(t) < 1) .fail(f, "t must be a non-empty numeric vector")
  if (xor(is.null(fn), is.null(ifn))) .fail(f, "fn and ifn go together")
  values <- matrix(as.double(values), nrow(values))
  one <- function(t) {
    times <- values[, 1]
    n <- nrow(values)
    i <- which(times <= t)
    i <- if (length(i)) max(i) else NA_integer_
    if (is.na(i)) return(values[1, -1])
    if (i == n || times[i] == t) return(values[i, -1])
    g <- (t - times[i]) / (times[i + 1] - times[i])
    if (g < 0 || g > 1) .fail(f, "linearity factor unbound, g not in [0;1]")
    if (is.null(fn)) values[i, -1] * (1 - g) + values[i + 1, -1] * g
    else ifn(fn(values[i, -1]) * (1 - g) + fn(values[i + 1, -1]) * g)
  }
  if (length(t) == 1) return(one(t))
  out <- matrix(NA_real_, length(t), ncol(values))
  for (k in seq_along(t)) out[k, ] <- c(t[k], one(t[k]))
  out
}

#' Fill NaN by interpolating the valid samples
#'
#' @param x Numeric vector.
#' @param method `"nearest"` (default), `"linear"` or `"spline"`; values outside the
#'   valid range are extrapolated.
#' @return `x` with the NaN replaced; unchanged when it holds none.
#' @family interpolation helpers
#' @keywords internal
#' @export
cvp_interp1_fixnan <- function(x, method = "nearest") {
  fn <- "interp1_fixnan"
  x <- .signal(x, fn, "x")
  idx <- which(!is.na(x))
  if (length(idx) == length(x)) return(x)
  if (length(idx) < 2) .fail(fn, "need at least two non-NaN values")
  cvp_interp1(as.double(idx), x[idx], as.double(seq_along(x)), method, extrap = TRUE)
}

#' Irregularly sampled tracks to a uniform time grid
#'
#' Each column of `X` (sampled at times `T`) is interpolated onto `nT`; times
#' outside `T` get `def`. `fn` and `ifn` transform the data before and after
#' interpolating. The `usemex` option of the MATLAB function is not needed.
#' @param T Sample times.
#' @param X Vector or matrix with one row per time in `T`.
#' @param nT New times.
#' @param fn,ifn Optional transform and its inverse (default identity).
#' @param method `"linear"`, `"nearest"` or `"spline"`.
#' @param def Value outside the range of `T`.
#' @return Matrix with `length(nT)` rows and `ncol(X)` columns.
#' @family interpolation helpers
#' @keywords internal
#' @export
cvp_irregsampling2uniformsampling <- function(T, X, nT, fn = NULL, ifn = NULL, method = "linear", def = NaN) {
  f <- "irregsampling2uniformsampling"
  T <- .signal(T, f, "T"); nT <- .signal(nT, f, "nT"); def <- .number(def, f, "def")
  X <- as.matrix(X)
  if (!is.numeric(X) || nrow(X) != length(T)) .fail(f, "X needs one row per time in T")
  if (is.null(fn) || is.null(ifn)) fn <- ifn <- identity
  out <- matrix(NaN, length(nT), ncol(X))
  for (h in seq_len(ncol(X)))
    out[, h] <- ifn(cvp_interp1(T, fn(X[, h]), nT, method, extrap = FALSE, fill = fn(def)))
  out
}

#' Harmonic amplitudes to a regular frequency axis
#'
#' Row `n` of `X` holds amplitudes of the harmonics of `f0s[n, 2]`. Each row with
#' at least two valid values is interpolated onto the bins `0 .. dftlen/2` of a
#' `dftlen`-point spectrum; other rows stay NaN. With `dcval`, a value is added at
#' 0 Hz and at 0.95 f0.
#' @param X Matrix of harmonic amplitudes (NaN for missing).
#' @param f0s Matrix whose second column is f0 in Hz, one row per row of `X`.
#' @param fs Sampling rate in Hz.
#' @param dftlen Number of bins of the full spectrum.
#' @param dcval Optional value at 0 Hz.
#' @param fn,ifn Optional transform and its inverse (default identity).
#' @param method `"linear"`, `"nearest"` or `"spline"`.
#' @param extrap `NULL` (the method's default), a fill value, or `"extrap"`.
#' @return A list with the matrix `X` and the frequency axis `F`.
#' @family interpolation helpers
#' @keywords internal
#' @export
cvp_harmscale2hertzscale <- function(X, f0s, fs, dftlen, dcval = NULL, fn = NULL, ifn = NULL, method = "linear", extrap = NULL) {
  f <- "harmscale2hertzscale"
  fs <- .rate(fs, f); dftlen <- .number(dftlen, f, "dftlen")
  if (!is.numeric(X) || !is.numeric(f0s) || length(dim(X)) != 2 || length(dim(f0s)) != 2 || ncol(f0s) < 2 || nrow(X) < nrow(f0s))
    .fail(f, "X and f0s must be matrices, f0s with at least two columns and no more rows than X")
  if (!is.null(dcval)) dcval <- .number(dcval, f, "dcval")
  if (is.null(fn) || is.null(ifn)) fn <- ifn <- identity
  if (!(is.null(extrap) || identical(extrap, "extrap") || (is.numeric(extrap) && length(extrap) == 1)))
    .fail(f, "extrap must be NULL, \"extrap\" or a number")
  F <- fs * (0:floor(dftlen / 2)) / dftlen
  interp <- function(x, y) {
    if (is.null(extrap)) cvp_interp1(x, y, F, method)
    else if (identical(extrap, "extrap")) cvp_interp1(x, y, F, method, extrap = TRUE)
    else cvp_interp1(x, y, F, method, extrap = FALSE, fill = extrap)
  }
  Xr <- matrix(NaN, nrow(f0s), length(F))
  for (n in seq_len(nrow(f0s))) {
    row <- X[n, ]
    idx <- which(!is.na(row))
    if (length(idx) < 2) next
    f0 <- f0s[n, 2]
    Xr[n, ] <- if (is.null(dcval)) ifn(interp(f0 * (idx - 1), fn(row[idx])))
               else ifn(interp(c(0, f0 * 0.95, f0 * idx), fn(c(dcval, dcval, row[idx]))))
  }
  list(X = Xr, F = F)
}

# MATLAB's a:s:b (positive step): the count tolerates rounding in (b - a) / s
.colon <- function(a, s, b) {
  if (anyNA(c(a, s, b))) return(NaN)   # MATLAB: a NaN end or step gives a single NaN
  if (!(s > 0) || b < a) return(numeric(0))
  n <- floor((b - a) / s + 2 * .Machine$double.eps * max(abs(a), abs(b)) / s)
  a + (0:n) * s
}

#' Analysis instants
#'
#' @param wav Signal (only its length is used).
#' @param fs Sampling rate in Hz.
#' @param tmargin Margin in seconds kept free at both ends.
#' @param usesampletimes Round the instants to sample times.
#' @param method `0` regular grid, `1` the f0 times, optionally subdivided, `2`
#'   instants adapted to the f0 curve. (COVAREP's default, 3, fails there as well.)
#' @param ... `method` 0: the step in seconds. Methods 1 and 2: the f0 matrix
#'   (time, f0) and the number of instants per f0 value (method 1) or per period
#'   (method 2).
#' @return Column vector of times in seconds.
#' @family interpolation helpers
#' @keywords internal
#' @export
cvp_gen_analysis_times <- function(wav, fs, tmargin, usesampletimes = TRUE, method = 3, ...) {
  fn <- "gen_analysis_times"
  wav <- .signal(wav, fn, "wav"); fs <- .rate(fs, fn); tmargin <- .number(tmargin, fn, "tmargin")
  usesampletimes <- .flag(usesampletimes, fn, "usesampletimes")
  if (!(method %in% 0:2)) .fail(fn, "method must be 0, 1 or 2")
  a <- list(...)
  wavdur <- (length(wav) - 1) / fs
  clean <- function(f0sin) {
    if (!is.numeric(f0sin) || length(dim(f0sin)) != 2 || ncol(f0sin) < 2) .fail(fn, "the f0 table must be a matrix with time and f0 columns")
    f0sin[!is.na(f0sin[, 2]) & is.finite(f0sin[, 2]) & f0sin[, 2] != 0, , drop = FALSE]
  }
  if (method == 0) {
    step <- .number(a[[1]], fn, "step")
    at <- if (usesampletimes) .colon(.mround(tmargin * fs) / fs, .mround(step * fs) / fs, .mround((wavdur - tmargin) * fs) / fs)
          else .colon(tmargin, step, wavdur - tmargin)
  } else if (method == 1) {
    f0sin <- a[[1]]; nb <- .number(a[[2]], fn, "nbperper")
    if (nb > 1) {
      f0sin <- clean(f0sin)
      at <- numeric(0)
      for (n in seq_len(nrow(f0sin) - 1)) at <- c(at, f0sin[n, 1] + (0:(nb - 1) / nb) * (f0sin[n + 1, 1] - f0sin[n, 1]))
    } else {
      if (!is.numeric(f0sin) || length(dim(f0sin)) != 2) .fail(fn, "the f0 table must be a matrix with time and f0 columns")
      at <- f0sin[, 1]
    }
  } else {
    f0sin <- clean(a[[1]]); nb <- .number(a[[2]], fn, "nbperper")
    if (nrow(f0sin) < 1) .fail(fn, "no valid f0 value")
    at <- numeric(0)
    nt <- tmargin
    while (nt < wavdur - tmargin) {
      at <- c(at, nt)
      f0 <- cvp_interp1td(f0sin, nt)[1]
      if (!(f0 > 0)) .fail(fn, "negative f0 would never advance the analysis instants")
      nt <- nt + (1 / nb) / f0
    }
  }
  at <- at[at > tmargin & at < wavdur - tmargin]
  if (usesampletimes) at <- .mround(fs * at) / fs
  matrix(at, ncol = 1)
}
