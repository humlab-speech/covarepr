# Small helpers of COVAREP's envelope/ folder (plan M3.3).

#' Pole radius from a bandwidth
#'
#' @param bw Bandwidth(s) in Hz.
#' @param fs Sampling rate in Hz.
#' @return `exp(-pi * bw / fs)`, same shape as `bw`.
#' @export
cvp_bandwidth2rootradius <- function(bw, fs) {
  if (!is.numeric(bw)) .fail("bandwidth2rootradius", "bw must be numeric")
  exp((-pi / .rate(fs, "bandwidth2rootradius")) * bw)
}

# The flags of env_interp's extrap_dcny, and a value sweep that a stalled step would never finish
.sins <- function(sins, fn) {
  if ((!is.numeric(sins) && !is.complex(sins)) || length(dim(sins)) != 2 || nrow(sins) < 2 || ncol(sins) < 1)
    .fail(fn, "sins must be a matrix with frequencies in row 1 and amplitudes in row 2")
  sins
}

#' Spectral envelope from sinusoidal parameters
#'
#' Interpolates the log amplitudes of the sinusoids onto the bins `0 .. dftlen/2`.
#' The track is mirrored around 0 Hz and Nyquist (five points) before interpolating,
#' as COVAREP does, so it needs at least five components. The `interp1fn` option of
#' the MATLAB function is not ported.
#' @param sins Matrix: row 1 frequencies in Hz, row 2 (complex) amplitudes.
#' @param fs Sampling rate in Hz.
#' @param dftlen Number of bins of the full spectrum.
#' @param extrap_dcny `0`/`FALSE` nothing; `TRUE` add a DC and Nyquist component; or
#'   two flags (DC, Nyquist).
#' @param method `"linear"`, `"nearest"` or `"spline"`.
#' @param extrap `NULL` (the method's default), a fill value, or `"extrap"`.
#' @return Column vector, the envelope (linear amplitude) at the bins.
#' @export
cvp_env_interp <- function(sins, fs, dftlen, extrap_dcny = 0, method = "linear", extrap = NULL) {
  fn <- "env_interp"
  sins <- .sins(sins, fn); fs <- .rate(fs, fn); dftlen <- .number(dftlen, fn, "dftlen")
  if (!(is.numeric(extrap_dcny) || is.logical(extrap_dcny)) || !length(extrap_dcny) %in% 1:2) .fail(fn, "extrap_dcny must be one or two flags")
  if (!(is.null(extrap) || identical(extrap, "extrap") || (is.numeric(extrap) && length(extrap) == 1)))
    .fail(fn, "extrap must be NULL, \"extrap\" or a number")
  fks <- Re(sins[1, ]); aks <- sins[2, ]
  nx <- length(extrap_dcny)
  if (sum(extrap_dcny)) {
    if (nx == 1 || (nx == 2 && extrap_dcny[1])) {
      if (fks[1] != 0) { fks <- c(0, fks); aks <- c(aks[1], aks) } else aks[1] <- aks[2]
    }
    if (nx == 1 || (nx == 2 && extrap_dcny[2])) {
      if (fks[length(fks)] != fs / 2) {
        mfd <- stats::median(diff(fks))
        if (!is.na(mfd) && mfd < 0.01) {
          if (!(mfd > 0)) .fail(fn, "the sinusoidal components are not increasing in frequency")
          warning(fn, ": the median frequency difference between sinusoidal components is smaller than 1 Hz; something is surely wrong in the sinusoidal parameters", call. = FALSE)
        }
        while (fks[length(fks)] < fs / 2 - mfd) { fks <- c(fks, fks[length(fks)] + mfd); aks <- c(aks, aks[length(aks)]) }
      }
    }
  }
  n <- length(fks)
  if (n < 6) .fail(fn, "need at least six components (after adding DC/Nyquist) to mirror the ends")
  if (fks[1] > 0) { fks <- c(-fks[4:1], fks); aks <- c(aks[4:1], aks) }
  else if (fks[1] == 0) { fks <- c(-fks[5:2], fks); aks <- c(aks[5:2], aks) }
  n <- length(fks)
  if (fks[n] < fs / 2) { fks <- c(fks, fs / 2 + (fs / 2 - fks[n:(n - 4)])); aks <- c(aks, aks[n:(n - 4)]) }
  else if (fks[n] == fs / 2) { fks <- c(fks, fs / 2 + (fs / 2 - fks[(n - 1):(n - 5)])); aks <- c(aks, aks[(n - 1):(n - 5)]) }
  bins <- fs * (0:floor(dftlen / 2)) / dftlen
  o <- order(fks); keep <- o[!duplicated(fks[o])]   # unique(): first occurrence of each value, ascending
  x <- fks[keep]; y <- log(abs(aks[keep]))
  E <- if (is.null(extrap)) cvp_interp1(x, y, bins, method)
       else if (identical(extrap, "extrap")) cvp_interp1(x, y, bins, method, extrap = TRUE)
       else cvp_interp1(x, y, bins, method, extrap = FALSE, fill = extrap)
  matrix(exp(E), ncol = 1)
}

#' Add DC and Nyquist components to sinusoidal parameters
#'
#' Drops components beyond Nyquist, then adds a DC component (and, with a method,
#' components up to Nyquist at the amplitude of the last one). Only the matrix form
#' of the MATLAB function is ported, not arrays of structures.
#' @param sins Matrix: row 1 frequencies in Hz, row 2 (complex) amplitudes (further rows are dropped).
#' @param fs Sampling rate in Hz.
#' @param method `0` extend with steps of `mf0`; `1` (default) spread the missing span evenly in steps of about `mf0`.
#' @param mf0 Median frequency step; default the median spacing of `sins`.
#' @return The extended matrix with two rows.
#' @export
cvp_env_extrap_sins_dcny <- function(sins, fs, method = 1, mf0 = NULL) {
  fn <- "env_extrap_sins_dcny"
  sins <- .sins(sins, fn); fs <- .rate(fs, fn); method <- .number(method, fn, "method")
  if (!is.null(mf0)) mf0 <- .number(mf0, fn, "mf0")
  fr <- function(s) Re(s[1, ])
  # as the .m: the tests look at the last frequency, the removal is at the front
  while (ncol(sins) > 0 && fr(sins)[ncol(sins)] < 0) sins <- sins[, -1, drop = FALSE]
  while (ncol(sins) > 0 && fr(sins)[ncol(sins)] > fs / 2) sins <- sins[, -ncol(sins), drop = FALSE]
  if (ncol(sins) < 2) .fail(fn, "need at least two components between 0 and fs/2")
  sins <- sins[1:2, , drop = FALSE]
  if (is.null(mf0)) mf0 <- stats::median(diff(fr(sins)))
  if (Re(sins[1, 1]) == 0) {
    sins[1:2, 1] <- c(0, sins[2, 2])
  } else if (Re(sins[1, 1]) > mf0 / 4) {
    sins <- cbind(c(0, sins[2, 1]), sins)
  }
  last <- function() Re(sins[1, ncol(sins)])
  if (method == 0) {
    if (last() != fs / 2) {
      if (!(mf0 > 0)) .fail(fn, "mf0 must be positive")
      while (last() < fs / 2 - mf0) sins <- cbind(sins, c(last() + mf0, sins[2, ncol(sins)]))
    }
  } else if (method == 1) {
    d <- fs / 2 - last()
    nbp <- ceiling(d / mf0)
    afs <- c(.colon(last() + d / nbp, d / nbp, fs / 2 - 0.5 * mf0), fs / 2)
    sins <- cbind(sins, rbind(afs, sins[2, ncol(sins)]))
  }
  unname(sins)
}

# Linear prediction of a segment weighted to flatten the harmonic structure
.fihr <- function(seg, fs, f0, order, fn, zp) {
  seg <- .signal(seg, fn, "Seg"); fs <- .rate(fs, fn); f0 <- .number(f0, fn, "F0_local"); order <- .whole(order, fn, "order")
  energy <- sum(seg^2)
  if (f0 > 0) {
    if (zp) {
      nfft <- 2048L
      if (length(seg) > nfft) .fail(fn, "Seg must be at most 2048 samples")
      x <- c(seg, numeric(nfft - length(seg)))
      z <- Re(stats::fft(abs(stats::fft(x)), inverse = TRUE)) / nfft
      z <- c(z[(nfft / 2 + 1):nfft], z[1:(nfft / 2)])
      m <- .mround(length(z) / 2); h <- .mround(length(seg) / 2)
      if (h < 1 || m - h < 1) .fail(fn, "Seg is too short")
      seg <- z[(m - h):(m + h - 1)]
    }
    tmp <- rep(1, length(seg))
    t <- seq_along(seg)
    I <- ceiling(f0 / 100)
    for (k in seq_len(I - 1)) tmp <- tmp + 2 * ((I - k) / I) * cos(2 * pi * (k / I) * f0 / fs * t)
    seg <- seg * tmp
  }
  list(LP = as.vector(cvp_lpc_mat(matrix(seg, ncol = 1), order)$a), Energy = energy)
}

#' Linear prediction with the harmonic structure flattened
#'
#' Weights the segment by `1 + 2 * sum_k (I - k) / I * cos(2 pi k / I * f0 / fs * t)`
#' with `I = ceil(f0 / 100)` (a short-time comb that spreads the harmonics), then
#' runs `lpc`. `env_fihrzp` first replaces the segment by the zero-padded
#' autocorrelation-like (inverse transform of the magnitude spectrum, centred) of
#' its 2048-point transform. With `F0_local <= 0` the segment is used unchanged.
#' @param Seg Segment (vector, treated as one column), already windowed.
#' @param Fs Sampling rate in Hz.
#' @param F0_local f0 of the segment in Hz.
#' @param order Prediction order.
#' @return A list with `LP` (the polynomial, leading 1) and `Energy` (`sum(Seg^2)`).
#' @name env_fihr
NULL

#' @rdname env_fihr
#' @export
cvp_env_fihr <- function(Seg, Fs, F0_local, order) .fihr(Seg, Fs, F0_local, order, "env_fihr", FALSE)
#' @rdname env_fihr
#' @export
cvp_env_fihrzp <- function(Seg, Fs, F0_local, order) .fihr(Seg, Fs, F0_local, order, "env_fihrzp", TRUE)

# Short-time energy of x over m samples, delayed by k, padded to length N + p (as COVAREP's stew)
.stew <- function(x, m, p, k) {
  sq <- c(numeric(k), x)^2
  n <- length(sq)
  w <- numeric(n + m - 1)
  for (j in 0:(m - 1)) w[1:n + j] <- w[1:n + j] + sq
  c(w, numeric(max(p - m, 0)))
}
.lp_args <- function(s, p, m, k, fn) {
  s <- .signal(s, fn, "s"); p <- .whole(p, fn, "p")
  m <- if (is.null(m)) p else .whole(m, fn, "m")
  k <- .whole(k, fn, "k")
  if (length(s) < 1 || p < 1 || m < 1 || k < 0) .fail(fn, "need a non-empty s, p >= 1, m >= 1 and k >= 0")
  if (all(s == 0)) s <- .Machine$double.eps * stats::rnorm(length(s))   # as the .m: R's generator
  list(s = s, p = p, m = m, k = k)
}
# MATLAB's R \\ r takes the Cholesky route for a symmetric matrix with a positive diagonal
.spd_solve <- function(R, r, fn) {
  a <- tryCatch({ U <- chol(R); backsolve(U, forwardsolve(t(U), r)) },
                error = function(e) tryCatch(solve(R, r), error = function(e) .fail(fn, "the normal equations are singular")))
  a
}
.normal_eq <- function(Y, N, fn) {
  R <- crossprod(Y) / N
  c(1, -.spd_solve(R[-1, -1, drop = FALSE], R[-1, 1], fn))
}

#' Weighted linear prediction with short-time energy weighting
#'
#' `env_wlp_ste` weights the prediction error by the short-time energy of the
#' signal over `m` samples delayed `k` samples (STE-WLP). `env_swlp_ste` is the
#' stabilised variant (SWLP) whose weights cannot increase the error faster than
#' the energy. An all-zero `s` is replaced by `eps` times normal noise, as in COVAREP
#' (R's generator; `set.seed` applies).
#' @param s Signal segment (vector).
#' @param p Prediction order.
#' @param m Length of the energy window (default `p`).
#' @param k Delay of the window in samples (default 1).
#' @return A list with the polynomial `A` (leading 1) and the weights `w`.
#' @name env_wlp_ste
NULL

#' @rdname env_wlp_ste
#' @export
cvp_env_wlp_ste <- function(s, p, m = NULL, k = 1) {
  fn <- "env_wlp_ste"
  a <- .lp_args(s, p, m, k, fn)
  N <- length(a$s); p <- a$p
  w <- .stew(a$s, a$m, p, a$k) + .Machine$double.eps
  if (length(w) < N + p) .fail(fn, "k must be at least 1 unless m > p (the weights are shorter than N + p)")
  wsr <- sqrt(w[1:(N + p)])
  Y <- matrix(0, N + p, p + 1)
  for (i in 0:p) Y[, i + 1] <- c(numeric(i), a$s, numeric(p - i)) * wsr
  list(A = .normal_eq(Y, N, fn), w = w)
}

#' @rdname env_wlp_ste
#' @export
cvp_env_swlp_ste <- function(s, p, m = NULL, k = 1) {
  fn <- "env_swlp_ste"
  a <- .lp_args(s, p, m, k, fn)
  s <- a$s; N <- length(s); p <- a$p
  w <- .stew(s, a$m, p, a$k) + .Machine$double.eps
  if (length(w) < N + p) .fail(fn, "k must be at least 1 unless m > p (the weights are shorter than N + p)")
  w <- w[1:(N + p)]
  Z <- matrix(0, N + p, p + 1)
  Z[, 1] <- sqrt(w)
  Y <- matrix(0, N + p, p + 1)
  Y[, 1] <- Z[, 1] * c(s, numeric(p))
  for (i in 1:p) {
    r <- (i + 1):(N + p)
    Z[r, i + 1] <- pmax(1, sqrt(w[r] / w[r - 1])) * Z[r - 1, i]
    Y[, i + 1] <- Z[, i + 1] * c(numeric(i), s, numeric(p - i))
  }
  list(A = .normal_eq(Y, N, fn), w = w)
}

#' Linear prediction weighted by the average magnitude of the signal (AVS-XLP)
#'
#' @param s Signal segment (vector); all zeros is replaced by `eps` times normal noise.
#' @param p Prediction order.
#' @param m Length of the recursive average (default `p`).
#' @return A list with the polynomial `A` (leading 1) and the `(p + 1)`-by-`(N + p)`
#'   weights `Z`.
#' @export
cvp_env_xlp_avs <- function(s, p, m = NULL) {
  fn <- "env_xlp_avs"
  a <- .lp_args(s, p, m, 0, fn)
  s <- a$s; N <- length(s); p <- a$p; m <- a$m
  x <- c(s, numeric(p))
  xp <- c(numeric(p), x)                                   # D[j, i] = x[i - j + 1], zeros before the start
  D <- matrix(xp[outer(0:p, 1:(N + p), function(j, i) i - j + p)], p + 1)
  Z <- matrix(0, p + 1, N + p)
  ac <- numeric(p + 1)
  mem <- (m - 1) / m
  for (i in 1:(N + p)) {
    ac <- mem * ac + (1 - mem) * (abs(D[1, i]) + abs(D[, i]))
    D[, i] <- D[, i] * ac
    Z[, i] <- ac
  }
  R <- tcrossprod(D) / N
  list(A = c(1, -.spd_solve(R[-1, -1, drop = FALSE], R[-1, 1], fn)), Z = Z)
}
