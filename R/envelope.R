# Small helpers of COVAREP's envelope/ folder (plan M3.3).

#' Pole radius from a bandwidth
#'
#' @param bw Bandwidth(s) in Hz.
#' @param fs Sampling rate in Hz.
#' @return `exp(-pi * bw / fs)`, same shape as `bw`.
#' @family spectral envelope estimation
#' @keywords internal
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
#' @family spectral envelope estimation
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
#' @family spectral envelope estimation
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
#'
#' Based on \insertCite{Drugman2014fihr;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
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
#'
#' Based on \insertCite{Ma1993,Magi2009,Pohjalainen2009;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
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
#' Based on \insertCite{Pohjalainen2010,Keronen2011;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param s Signal segment (vector); all zeros is replaced by `eps` times normal noise.
#' @param p Prediction order.
#' @param m Length of the recursive average (default `p`).
#' @return A list with the polynomial `A` (leading 1) and the `(p + 1)`-by-`(N + p)`
#'   weights `Z`.
#' @family spectral envelope estimation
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

.genlog <- function(x, gamma) if (gamma == 0) log(x) else (x^gamma - 1) / gamma
.igenlog <- function(y, gamma) if (gamma == 0) exp(y) else exp(log(gamma * y + 1) / gamma)
.hamming <- function(L) if (L == 1) 1 else 0.54 - 0.46 * cos(2 * pi * (0:(L - 1)) / (L - 1))

.env_te <- function(S, order, mode, maxit, prec, pf, gamma, fn) {
  if (ncol(S) == 1) S <- t(S)
  fnlog <- if (is.null(gamma)) log else function(x) .genlog(x, gamma)
  fnexp <- if (is.null(gamma)) exp else function(y) .igenlog(y, gamma)
  dblim <- log(10^(prec / 20))
  N <- ncol(S)
  if (N %% 2 == 1 && bitwAnd(mode, 513L) != 0) .fail(fn, "an odd dftlen needs mode 0 (COVAREP indexes end/2)")
  order <- min(order, N / 2 - 1)
  if (bitwAnd(mode, 1L)) {
    order <- min(.mround(1.2 * order), N / 2 - 1)
    win <- .hamming(2 * order + 1)
    win <- win[(order + 1):(2 * order + 1)]
  }
  if (order != trunc(order) || order < 1) .fail(fn, "order must be a whole number between 1 and dftlen/2 - 1")
  A <- fnlog(abs(S))
  nr <- nrow(S)
  cc <- matrix(0, nr, 1 + order)
  half <- N %/% 2 + 1
  mirror <- function(h) cbind(h, Conj(h[, (ncol(h) - 1):2, drop = FALSE]))
  if (bitwAnd(mode, 512L)) {
    pE <- mirror(.env_te(S, .mround(order / pf), 1L, 200, 2, 2, NULL, fn)$E)
    slim <- .mround(0.25 * N / order)
    if (slim >= 1) A[, 1:slim] <- fnlog(abs(pE[, 1:slim]))
    r <- (half - slim + 2):half
    if (length(r) && r[1] <= half) A[, r] <- fnlog(abs(pE[, r]))
    A <- mirror(A[, 1:half, drop = FALSE])
  }
  # The loop keeps one spectrum per column, so mvfft needs no transposes. Same values and operations as row-wise
  # (row sums still go through rowSums), hence the same bits.
  A <- t(A)
  A0 <- A
  n <- 0
  lVf <- matrix(NA_complex_, N, nr)
  idxf <- seq_len(nr)
  lV <- NULL
  cc <- t(cc)
  ccN <- matrix(0, N, nr)                         # cc zero-padded to N
  while (n < maxit) {
    cca <- Re(stats::mvfft(A, inverse = TRUE)) / N
    ccp <- rbind(cca[1, ], 2 * cca[2:(1 + order), , drop = FALSE])
    if (bitwAnd(mode, 1L)) {
      Eo <- sqrt(rowSums(t(2 * cca[if (order + 2 <= N / 2) (order + 2):(N / 2) else integer(0), , drop = FALSE])^2))
      Ei <- sqrt(rowSums(t(ccp[1:(order + 1), , drop = FALSE])^2))
      lambda <- (Ei + Eo) / Ei
      cc <- (win %o% lambda) * (ccp - cc) + cc    # Eq. (5) in the reference
    } else cc <- ccp
    ccN[seq_len(1 + order), ] <- cc
    lV <- stats::mvfft(ccN)
    rlV <- Re(lV)
    A <- pmax(A, rlV)
    D <- A0 - rlV
    maxdiff <- vapply(seq_len(ncol(D)), function(j) max(D[, j]), 0)
    n <- n + 1
    idx <- maxdiff <= dblim
    if (any(idx)) {
      lVf[, idxf[idx]] <- lV[, idx]
      if (all(idx) || n >= maxit) {
        if (!all(idx)) .fail(fn, "rows converged in the last iteration while others did not (COVAREP's assignment fails)")
      }
      idxf <- idxf[!idx]
      A <- A[, !idx, drop = FALSE]; cc <- cc[, !idx, drop = FALSE]; A0 <- A0[, !idx, drop = FALSE]
      ccN <- ccN[, !idx, drop = FALSE]
    }
    if (ncol(A) == 0) { lV <- NULL; break }
  }
  if (length(idxf)) lVf[, idxf] <- lV
  lVf <- t(lVf[1:half, , drop = FALSE])
  list(E = fnexp(lVf), cc = t(cc), n = n)
}

#' True envelope of a spectrum
#'
#' Iterative cepstral smoothing (true envelope): the log amplitude is replaced by
#' the larger of itself and its cepstrally smoothed version until the smoothed
#' curve is within `prec` dB of the data. The result is complex: `exp` of the
#' transform of the cepstrum, i.e. the minimum-phase envelope. The `winlen` argument
#' of the MATLAB function (not implemented there) is left out.
#'
#' Based on \insertCite{Roebel2005dafx,Roebel2005icmc,Roebel2007,Imai1983;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param S Full spectra, one per row (a column is one spectrum).
#' @param order Cepstral order.
#' @param mode Bit 1: smoothing window; bit 512: presmoothing of the ends. Default 513. An odd
#'   `dftlen` works only with `mode = 0` (COVAREP indexes `end/2`).
#' @param maxit Maximum number of iterations.
#' @param prec Precision in dB.
#' @param presmooth_factor Order divisor for the presmoothing.
#' @param gamma Optional generalised-log exponent (`NULL` is the plain log).
#' @return A list: `E` (half spectra, one row each), the cepstra `cc` of the rows that
#'   did not converge, and the iteration count `n`.
#' @family spectral envelope estimation
#' @export
cvp_env_te <- function(S, order, mode = 513, maxit = 200, prec = 2, presmooth_factor = 2, gamma = NULL) {
  fn <- "env_te"
  if (!(is.numeric(S) || is.complex(S)) || length(dim(S)) > 2 || length(S) < 4) .fail(fn, "S must be a numeric or complex vector or matrix")
  S <- if (is.null(dim(S))) matrix(S, 1) else S
  if (nrow(S) == 0) .fail(fn, "S has no rows")
  if (!is.null(gamma)) gamma <- .number(gamma, fn, "gamma")
  .env_te(S, .number(order, fn, "order"), .whole(mode, fn, "mode"), .whole(maxit, fn, "maxit"), .number(prec, fn, "prec"),
          .number(presmooth_factor, fn, "presmooth_factor"), gamma, fn)
}

#' Mel cepstrum of the true envelope, as `COVAREP_feature_extraction`
#'
#' The chain COVAREP uses for its MCEP features: the half spectra of the sinusoidal frames go through
#' `hspec2spec`, then `env_te` of order `round(0.5 * fs / f0)` per frame (frames of equal order are
#' processed together), then `hspec2fwcep` of the conjugated envelope. The envelope `E`, which the
#' MATLAB script discards, is returned too.
#'
#' @param frames Frames from `cvp_sin_analysis(..., frames_keepspec = TRUE)$frames` (each with `S` and `f0`).
#' @param fs Sampling rate in Hz.
#' @param order Order of the mel cepstrum (default 24).
#' @return A list: `E` (one half-spectrum envelope per row, in frame order), `mcep` (one row of `order + 1`
#'   coefficients per frame) and `te_order` (the `env_te` order of each frame).
#' @family spectral envelope estimation
#' @export
cvp_mcep_te <- function(frames, fs, order = 24) {
  fn <- "mcep_te"
  fs <- .rate(fs, fn); order <- .whole(order, fn, "order")
  if (!is.list(frames) || !length(frames) || !all(vapply(frames, function(f) is.list(f) && !is.null(f$S) && is.numeric(f$f0), TRUE)))
    .fail(fn, "frames must be a list of frames with S and f0 (cvp_sin_analysis with frames_keepspec = TRUE)")
  M <- length(frames)
  te <- .mround(0.5 * fs / vapply(frames, function(f) f$f0, 0))
  spec <- matrix(cvp_hspec2spec_raw(do.call(rbind, lapply(frames, function(f) as.complex(f$S))), TRUE), M)
  E <- NULL
  mcep <- matrix(0, M, order + 1)
  for (o in sort(unique(te))) {
    idx <- which(te == o)
    Eo <- cvp_env_te(spec[idx, , drop = FALSE], o)$E
    if (is.null(E)) E <- matrix(0i, M, ncol(Eo))
    E[idx, ] <- Eo
    for (k in seq_along(idx)) mcep[idx[k], ] <- cvp_hspec2fwcep_raw(Conj(Eo[k, ]), fs, order)
  }
  list(E = E, mcep = mcep, te_order = te)
}

# Log amplitude as MATLAB's log: complex for negative or complex input, real when no imaginary part remains
.logamp <- function(a) { l <- log(as.complex(a)); if (all(Im(l) == 0)) Re(l) else l }
.frames <- function(af, fn, single = FALSE) {
  if (single && !is.null(af$sins)) af <- list(af)
  ok <- is.list(af) && length(af) >= 1 && all(vapply(af, function(x) is.list(x) && !is.null(x$sins) && length(dim(x$sins)) == 2 && nrow(x$sins) >= 2, TRUE))
  if (!ok) .fail(fn, "af must be a frame (list with a `sins` matrix) or a list of frames")
  af
}
.solve_c <- function(R, r, fn) {
  if (is.complex(r)) .spd_solve(R, Re(r), fn) + 1i * .spd_solve(R, Im(r), fn) else .spd_solve(R, r, fn)
}
.cc_envelope <- function(cc, dftlen) {
  x <- c(cc, numeric(dftlen - length(cc)))
  stats::fft(x)[1:(dftlen %/% 2 + 1)]
}
.dce_args <- function(fs, order, extrap_dcny, scale, Bw, lr, dftlen, lr0, fn) {
  if (!is.null(scale)) .fail(fn, "scale is not ported (COVAREP's SFA branch fails there; the frequency-scale functions are not part of the port)")
  fs <- .rate(fs, fn); order <- .whole(order, fn, "order"); extrap_dcny <- .flag(extrap_dcny, fn, "extrap_dcny")
  Bw <- if (is.null(Bw)) 2000 * (fs / 16000) else .number(Bw, fn, "Bw")
  lr <- if (is.null(lr)) lr0 else .number(lr, fn, "lr")
  dftlen <- .whole(dftlen, fn, "dftlen")
  if (order < 1 || dftlen < order + 1 || !(Bw > 0)) .fail(fn, "need order >= 1, dftlen > order and Bw > 0")
  list(fs = fs, order = order, extrap = extrap_dcny, Bw = Bw, lr = lr, dftlen = dftlen)
}

#' Discrete cepstrum envelope from sinusoids (single frame)
#'
#' Regularised weighted least-squares fit of a cepstrum to the log amplitudes of the
#' sinusoids (DCE-SFA). The frequency-`scale` option is not ported (it fails in COVAREP).
#'
#' Based on \insertCite{Galas1991,CampedelOudot2001;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param af A frame: a list with a matrix `sins` (row 1 frequencies in Hz, row 2 amplitudes, possibly complex).
#' @param fs Sampling rate in Hz.
#' @param order Cepstral order.
#' @param extrap_dcny Add DC and Nyquist components first (`cvp_env_extrap_sins_dcny`).
#' @param scale Must be `NULL`.
#' @param Bw Gaussian weight width in Hz (default `2000 * fs / 16000`).
#' @param lr Regularisation (default 0.035).
#' @param dftlen Length of the transform for `E`.
#' @return A list with the cepstrum `cc` (length `order + 1`) and the half-spectrum `E`.
#' @family spectral envelope estimation
#' @export
cvp_env_dce_sfa <- function(af, fs, order, extrap_dcny = TRUE, scale = NULL, Bw = NULL, lr = NULL, dftlen = 4096) {
  fn <- "env_dce_sfa"
  a <- .dce_args(fs, order, extrap_dcny, scale, Bw, lr, dftlen, 0.035, fn)
  sins <- .frames(af, fn, TRUE)[[1]]$sins
  if (a$extrap) sins <- cvp_env_extrap_sins_dcny(sins, a$fs)
  fk <- Re(sins[1, ]); ak <- .logamp(sins[2, ])
  wk <- exp(-fk^2 / (2 * a$Bw * a$Bw)); wk <- wk / sum(wk)
  Bk <- cbind(1, cos((2 * pi * fk / a$fs) %o% seq_len(a$order)))
  BWB <- t(Bk) %*% (wk * Bk)
  rt <- t(Bk) %*% (wk * ak)
  if (a$lr > 0) BWB <- BWB + a$lr * diag(nrow(BWB))
  cc <- as.vector(.solve_c(BWB, as.vector(rt), fn))
  list(cc = cc, E = exp(.cc_envelope(cc, a$dftlen)))
}

#' Discrete cepstrum envelope from sinusoids of several frames
#'
#' Multi-frame analysis (DCE-MFA): one cepstrum for all frames with a log-energy
#' correction per frame, iterated until the error improves by less than 0.1%.
#' The frequency-`scale` option is not ported.
#'
#' Based on \insertCite{Shiga2003,CampedelOudot2001;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @inheritParams cvp_env_dce_sfa
#' @param af A list of frames (each a list with a matrix `sins`).
#' @param lr Regularisation (default 0).
#' @return A list: the cepstrum `cc`, the log-energy corrections `Dk`, the half-spectrum `E`
#'   and `a`, the corrected log amplitudes of each frame.
#' @family spectral envelope estimation
#' @export
cvp_env_dce_mfa <- function(af, fs, order, extrap_dcny = TRUE, scale = NULL, Bw = NULL, lr = NULL, dftlen = 4096) {
  fn <- "env_dce_mfa"
  a <- .dce_args(fs, order, extrap_dcny, scale, Bw, lr, dftlen, 0, fn)
  af <- .frames(af, fn)
  M <- length(af)
  fk <- ak <- Bk <- wk <- vector("list", M)
  BWB <- 0; rt <- 0; erI <- 0
  quad <- function(h, w) Re(sum(Conj(h) * w * h))
  for (k in seq_len(M)) {
    sins <- af[[k]]$sins
    if (a$extrap) sins <- cvp_env_extrap_sins_dcny(sins, a$fs)
    fk[[k]] <- Re(sins[1, ]); ak[[k]] <- .logamp(sins[2, ])
    Nk <- length(fk[[k]])
    Bk[[k]] <- cbind(1, 2 * cos((2 * pi * fk[[k]] / a$fs) %o% seq_len(a$order)))
    wk[[k]] <- exp(-fk[[k]]^2 / (2 * a$Bw * a$Bw)) / Nk
    BWB <- BWB + t(Bk[[k]]) %*% (wk[[k]] * Bk[[k]])
    dk <- sum(wk[[k]] * ak[[k]]) / sum(wk[[k]])
    erI <- erI + quad(ak[[k]] - dk, wk[[k]])
    rt <- rt + t(Bk[[k]]) %*% (wk[[k]] * (ak[[k]] - dk))
  }
  A <- if (a$lr == 0) BWB else BWB + a$lr * diag(nrow(BWB))
  cc <- as.vector(.solve_c(A, as.vector(rt), fn)); cc[1] <- 0
  iter <- 1
  repeat {
    er <- 0; rt <- 0; Dk <- numeric(M)
    for (k in seq_len(M)) {
      dk <- sum(wk[[k]] * (ak[[k]] - Bk[[k]] %*% cc)) / sum(wk[[k]])
      h <- ak[[k]] - dk - as.vector(Bk[[k]] %*% cc)
      er <- er + quad(h, wk[[k]])
      rt <- rt + t(Bk[[k]]) %*% (wk[[k]] * (ak[[k]] - dk))
      Dk[k] <- dk
    }
    cc <- as.vector(.solve_c(A, as.vector(rt), fn)); cc[1] <- 0
    if (abs((erI - er) / er) < 0.001) break
    if (iter >= 1000) .fail(fn, "no convergence in 1000 iterations")
    erI <- er; iter <- iter + 1
  }
  ci <- (M - 1) %/% 2 + 1
  cc[1] <- cc[1] + Dk[ci]
  Dk <- Dk - Dk[ci]
  cc[-1] <- 2 * cc[-1]
  list(cc = cc, Dk = Dk, E = exp(.cc_envelope(cc, a$dftlen)), a = Map(function(x, d) x - d, ak, Dk))
}

#' Envelope from the derivative of the log amplitude (dLI-MFA)
#'
#' Averages (Hamming-weighted) the frequency derivative of the interpolated log
#' amplitude over frames, integrates it, and fixes the level on the centre frame
#' between 0 and 4 kHz.
#'
#' Based on \insertCite{Degottex2015dli;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param af A list of frames (each a list with a matrix `sins`).
#' @param fs Sampling rate in Hz.
#' @param dftlen Even number of bins of the full spectrum.
#' @param extrap_dcny Add DC and Nyquist components first.
#' @return The half-spectrum envelope (`dftlen / 2 + 1` values, linear amplitude).
#' @family spectral envelope estimation
#' @export
cvp_env_dli_mfa <- function(af, fs, dftlen, extrap_dcny = TRUE) {
  fn <- "env_dli_mfa"
  fs <- .rate(fs, fn); dftlen <- .whole(dftlen, fn, "dftlen"); extrap_dcny <- .flag(extrap_dcny, fn, "extrap_dcny")
  if (dftlen %% 2 != 0 || dftlen < 2) .fail(fn, "dftlen must be even")
  af <- .frames(af, fn)
  sl <- lapply(af, function(x) if (extrap_dcny) cvp_env_extrap_sins_dcny(x$sins, fs) else x$sins)
  F <- fs * (0:(dftlen / 2)) / dftlen
  M <- length(sl)
  dA <- NULL
  for (k in seq_len(M)) {
    A <- cvp_interp1(Re(sl[[k]][1, ]), .logamp(sl[[k]][2, ]), F, "linear", extrap = TRUE)
    dA <- rbind(dA, diff(A))
  }
  win <- .hamming(M); win <- win / sum(win)
  mA <- colSums(dA * win)
  E <- cumsum(mA)
  E <- c(E[1], E)
  ci <- (M - 1) %/% 2 + 1
  fc <- Re(sl[[ci]][1, ])
  ek <- cvp_interp1(F, E, fc, "linear")
  ak <- .logamp(sl[[ci]][2, ])
  idx <- which(fc > 0 & fc < 4000)
  exp(E + mean(ak[idx]) - mean(ek[idx]))
}

# Leja ordering of the roots (not part of COVAREP): start at the largest modulus, then take the root
# maximising the product of the distances to those already chosen
.leja <- function(v) {
  n <- length(v)
  if (n < 2) return(v)
  out <- v[which.max(Mod(v))]
  rest <- v[-which.max(Mod(v))]
  while (length(rest)) {
    score <- vapply(rest, function(z) sum(log(Mod(z - out) + .Machine$double.xmin)), 0)
    k <- which.max(score)
    out <- c(out, rest[k]); rest <- rest[-k]
  }
  out
}
.poly <- function(v) { p <- 1; for (z in v) p <- c(p, 0) - z * c(0, p); p }
.roots <- function(a) {
  nz <- which(a != 0)
  if (!length(nz)) return(complex(0))
  core <- a[nz[1]:nz[length(nz)]]
  c(if (length(core) > 1) polyroot(rev(core)) else complex(0), complex(length(a) - nz[length(nz)]))
}

#' Move the roots of a polynomial inside a circle
#'
#' Roots with modulus above `modmax` are put on the circle of radius `modmax` (same
#' angle), and the polynomial is rebuilt from the roots in Leja order. Stable
#' polynomials are returned unchanged. Unlike COVAREP, which needs a `leja` function
#' it does not contain (MATLAB fails for any unstable input), this works for every input,
#' so only the stable case is checked against MATLAB. Roots come from `polyroot`.
#' @param a Polynomial coefficients (descending powers, leading nonzero first).
#' @param modmax Largest root modulus.
#' @return Column vector of coefficients.
#' @family spectral envelope estimation
#' @keywords internal
#' @export
cvp_polystab2 <- function(a, modmax = 1) {
  fn <- "polystab2"
  if (!(is.numeric(a) || is.complex(a)) || !length(a) || any(!is.finite(a))) .fail(fn, "a must be a non-empty finite numeric or complex vector")
  a <- as.vector(a); modmax <- .number(modmax, fn, "modmax")
  b <- a
  v <- .roots(a)
  idx <- Mod(v) > modmax
  it <- 0
  while (any(idx)) {
    if ((it <- it + 1) > 100) { warning(fn, ": roots did not settle inside the circle after 100 passes", call. = FALSE); break }
    v[idx] <- modmax * exp(1i * Arg(v[idx]))
    b <- a[which(a != 0)[1]] * .poly(.leja(v))
    if (!is.complex(a)) b <- Re(b)
    a <- b
    v <- .roots(a)
    idx <- Mod(v) > modmax
  }
  matrix(b, ncol = 1)
}

#' Discrete all-pole (DAP) envelope
#'
#' Fits an all-pole model to the sinusoidal peaks by iterating the Itakura-Saito
#' criterion (Eq. 14 in El-Jaroudi and Makhoul). The Leja-ordered stabilisation with
#' `minbw` uses `cvp_polystab2`, which MATLAB cannot run when it has to move a root,
#' so results with `minbw` have no MATLAB reference. The debug plots are not ported.
#'
#' Based on \insertCite{ElJaroudi1991;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param sins Matrix: row 1 frequencies in Hz, row 2 (complex) amplitudes.
#' @param fs Sampling rate in Hz.
#' @param order AR order.
#' @param dftlen Length of the full spectrum for `E`.
#' @param opt List overriding the defaults `maxit = 50`, `alpha = 0.5`,
#'   `dISthresh = 10e-7` and `minbw = NULL` (minimum pole bandwidth in Hz).
#' @return A list with the gain `g`, the AR polynomial `a` (leading 1) and the half spectrum `E`.
#' @family spectral envelope estimation
#' @export
cvp_env_dap <- function(sins, fs, order, dftlen = 4096, opt = list()) {
  fn <- "env_dap"
  sins <- .sins(sins, fn); fs <- .rate(fs, fn); order <- .whole(order, fn, "order"); dftlen <- .whole(dftlen, fn, "dftlen")
  o <- utils::modifyList(list(maxit = 50, alpha = 0.5, dISthresh = 10e-7, minbw = NULL), as.list(opt))
  if (order < 1 || ncol(sins) < 2) .fail(fn, "need order >= 1 and at least two sinusoids")
  minrr <- if (!is.null(o$minbw)) cvp_bandwidth2rootradius(o$minbw, fs)
  wm <- 2 * pi * Re(sins[1, ]) / fs
  P <- Mod(sins[2, ])
  N <- length(P)
  B <- exp(-1i * (wm %o% (0:order)))
  Binv <- exp(1i * (wm %o% (0:order)))
  R <- as.vector((1 / N) * Re(matrix(P^2, 1) %*% Binv))
  Rmat <- outer(0:order, 0:order, function(i, j) R[abs(i - j) + 1])
  Rmatinv <- tryCatch(solve(Rmat), error = function(e) .fail(fn, "the autocorrelation matrix is singular"))
  lv <- cvp_levinson(R, order)
  a <- as.vector(lv$a) / sqrt(lv$e)
  err <- rep(NA_real_, o$maxit)
  it <- 1; cont <- TRUE
  while (cont && it < o$maxit) {
    A <- as.vector(B %*% a)
    h <- (1 / N) * Re(as.vector(t(B) %*% (1 / A)))
    anew <- a * (1 - o$alpha) + o$alpha * as.vector(Rmatinv %*% h)
    if (!is.null(minrr)) anew <- as.vector(cvp_polystab2(anew, minrr))
    Phat <- 1 / Mod(as.vector(B %*% anew))
    err[it] <- 1 / N * sum(P / Phat - log(P / Phat) - 1)
    if (it > 2) cont <- err[it - 1] - err[it] > o$dISthresh
    a <- anew
    it <- it + 1
  }
  g <- 1 / a[1]
  a <- a / a[1]
  list(g = g, a = a, E = cvp_gba2hspec(g, 1, a, dftlen))
}

#' Relative phase shift (PD, RPS) of harmonics
#'
#' Phase distortion or relative phase shift of the harmonic phases of each frame,
#' optionally after removing the minimum-phase vocal tract phase estimated from the
#' amplitude envelope. Harmonics a frame lacks get random phase (R's generator; `set.seed`
#' applies).
#'
#' Based on \insertCite{Degottex2011phasedist,Degottex2010thesis,Tahon2012,Saratxaga2009,Saratxaga2012,Koutsogiannaki2014;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param frames A list of frames, each a list with `t` (time), `f0` (Hz) and `sins`, a
#'   matrix with rows frequency, amplitude and phase and the DC component in column 1.
#' @param fs Sampling rate in Hz.
#' @param opt List overriding the defaults `pd_vtf_rm = TRUE`, `dc_phase = 0` (`NA`: leave the
#'   DC phase), `polarity_inv = FALSE`, `pd_method = 1` (0 instantaneous phase, 1 PD, 2 RPS),
#'   `harm2freq = FALSE` and `dftlen = 4096`. The `usemex` option is not needed.
#' @return A list with the phase matrix `PE` (one row per frame, wrapped), the amplitude
#'   envelopes `AE` (`NULL` without `pd_vtf_rm`) and the options used.
#' @family spectral envelope estimation
#' @export
cvp_phase_rpspd <- function(frames, fs, opt = list()) .phase_rpspd(frames, fs, opt, stats::runif)

.phase_rpspd <- function(frames, fs, opt, rand) {
  fn <- "phase_rpspd"
  fs <- .rate(fs, fn)
  o <- utils::modifyList(list(pd_vtf_rm = TRUE, dc_phase = 0, polarity_inv = FALSE, pd_method = 1,
                              harm2freq = FALSE, dftlen = 4096), as.list(opt))
  o$dftlen <- .whole(o$dftlen, fn, "dftlen")
  if (!is.list(frames) || !length(frames) || !all(vapply(frames, function(x)
    is.list(x) && is.numeric(x$t) && is.numeric(x$f0) && is.numeric(x$sins) && length(dim(x$sins)) == 2 && nrow(x$sins) >= 3 && ncol(x$sins) >= 2, TRUE)))
    .fail(fn, "frames must be a list of lists with t, f0 and a 3-row sins matrix with at least two columns (DC first)")
  if (o$dftlen %% 2 != 0) .fail(fn, "dftlen must be even")
  if (!(o$pd_method %in% 0:2)) .fail(fn, "pd_method must be 0, 1 or 2")
  nf <- length(frames)
  f0s <- cbind(vapply(frames, function(x) as.double(x$t), 0), vapply(frames, function(x) as.double(x$f0), 0))
  Hmax <- max(vapply(frames, function(x) ncol(x$sins) - 1, 0), 0)
  AE <- NULL
  half <- o$dftlen / 2 + 1
  if (o$pd_vtf_rm) {
    F <- fs * (0:(o$dftlen / 2)) / o$dftlen
    AE <- matrix(0, nf, half)
    for (n in seq_len(nf)) {
      E <- as.vector(cvp_env_interp(frames[[n]]$sins[1:2, -1, drop = FALSE], fs, o$dftlen, TRUE, "linear"))
      AE[n, ] <- E[1:half]
      full <- c(E[1:half], Conj(E[(half - 1):2]))        # hspec2spec
      M <- cvp_spec2minphasespec(full)$M[1:half]
      K <- ncol(frames[[n]]$sins)
      fks <- f0s[n, 2] * (0:(K - 1))
      vtfp <- cvp_interp1(F, cvp_unwrap(Arg(M)), fks, "linear", extrap = FALSE, fill = 0)
      frames[[n]]$sins[3, ] <- cvp_wrap(frames[[n]]$sins[3, ] - vtfp)
    }
  }
  PE <- matrix(cvp_wrap(2 * pi * rand(nf * (1 + Hmax))), nf, 1 + Hmax)
  for (n in seq_len(nf)) {
    K <- ncol(frames[[n]]$sins)
    Ks <- 0:(K - 1)
    pk <- frames[[n]]$sins[3, ]
    if (!is.na(o$dc_phase)) pk[1] <- o$dc_phase
    if (o$polarity_inv) pk <- pk + pi
    ppk <- switch(o$pd_method + 1, pk, diff(cvp_unwrap(pk - Ks * pk[2])), pk - Ks * pk[2])
    mino <- min(length(ppk), 1 + Hmax)
    PE[n, 1:mino] <- ppk[1:mino]
  }
  PE <- matrix(cvp_wrap(as.vector(PE)), nf, 1 + Hmax)
  if (o$harm2freq) {
    dc <- if (is.na(o$dc_phase)) NULL else o$dc_phase
    PE <- cvp_harmscale2hertzscale(PE, f0s, fs, o$dftlen, dc, cvp_unwrap, cvp_wrap, "linear", NaN)$X
    idx <- which(is.na(PE))
    if (length(idx)) PE[idx] <- cvp_wrap(2 * pi * rand(length(idx)))
    PE <- matrix(PE, nf)
  }
  list(PE = PE, AE = AE, opt = o)
}
