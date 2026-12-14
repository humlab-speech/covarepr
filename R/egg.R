# Electroglottograph (EGG) analysis, COVAREP's glottalsource/egg (plan M7).

# MATLAB xcorr of x (and y) up to a common length: lags -(m-1):(m-1), r(k) = sum_n x(n + k) y(n)
.xcorr <- function(x, y = NULL, coeff = FALSE) {
  auto <- is.null(y)
  if (auto) y <- x
  m <- max(length(x), length(y))
  x <- c(x, numeric(m - length(x))); y <- c(y, numeric(m - length(y)))
  nf <- 2^ceiling(log2(2 * m - 1))
  r <- Re(stats::fft(stats::fft(c(x, numeric(nf - m))) * Conj(stats::fft(c(y, numeric(nf - m)))), inverse = TRUE)) / nf
  r <- c(r[(nf - m + 2):nf], r[1:m])
  if (coeff) r <- r / (if (auto) r[m] else sqrt(sum(x^2) * sum(y^2)))
  r
}
.fix <- function(x) trunc(x)

#' Peaks of a signal (EGG helper)
#'
#' With `seuil <= 1` the local maxima at least `seuil` times the global maximum; with `seuil > 1` the peaks of a
#' quasi-periodic signal of about `seuil` samples per period, tracked from period to period.
#' @param s Signal.
#' @param seuil Relative threshold (at most 1) or approximate period in samples.
#' @return A list with the peak values `val` and indices `ind` (1-based).
#' @export
cvp_picdetect <- function(s, seuil = 0) {
  fn <- "PicDetect"
  s <- .signal(s, fn, "s"); seuil <- .number(seuil, fn, "seuil")
  if (seuil <= 1) {
    if (length(s) < 3) return(list(val = numeric(0), ind = integer(0)))
    sd <- diff(s)
    s1 <- sd[-length(sd)]; s2 <- sd[-1]
    ind <- which(sign(s1 * s2) == -1 & sign(s2) < 0) + 1
    val <- s[ind]
    keep <- which(val >= seuil * max(s))
    return(list(val = val[keep], ind = ind[keep]))
  }
  n0 <- seuil
  n <- length(s)
  top <- min(.fix(3 * n0 / 2), n)
  indmax <- which.max(s[1:top])
  indpic <- if (indmax > .fix(1.1 * n0)) which.max(s[1:.fix(1.1 * n0)]) else indmax
  ind <- indpic
  i <- 1
  while (ind[i] + .fix(1.1 * n0) < n) {
    i <- i + 1
    lo <- ind[i - 1] + .fix(n0 / 2); hi <- min(n, ind[i - 1] + .fix(3 * n0 / 2))
    if (lo > hi) .fail(fn, "the period estimate is too short to track peaks")
    ind[i] <- which.max(s[lo:hi]) + lo - 1
  }
  list(val = s[ind], ind = ind)
}

.gauspuls <- function(t, fc, bw) {
  ref <- 10^(-6 / 20)
  a <- -(pi * fc * bw)^2 / (4 * log(ref))
  cos(2 * pi * fc * t) * exp(-a * t^2)
}

#' Number of peaks of a quasi-periodic signal (EGG helper)
#'
#' Correlates the signal with a train of Gaussian-modulated pulses at the period of `f0` and counts the peaks of the
#' correlation above `seuil` of its maximum (as COVAREP's `NombredePics`, including its one-sample lag offset).
#' @param s Signal.
#' @param f0 Fundamental frequency in Hz.
#' @param Fe Sampling rate in Hz.
#' @param seuil Peak threshold relative to the maximum.
#' @param BW Fractional bandwidth of the pulses.
#' @return Number of peaks.
#' @export
cvp_nombredepics <- function(s, f0, Fe, seuil, BW) {
  fn <- "NombredePics"
  s <- .signal(s, fn, "s"); f0 <- .number(f0, fn, "f0"); Fe <- .rate(Fe, fn); seuil <- .number(seuil, fn, "seuil"); BW <- .number(BW, fn, "BW")
  if (!(f0 > 0)) .fail(fn, "f0 must be positive")
  d0 <- Fe / f0
  N <- length(s)
  ind <- which(s == max(s))[1]
  indpos <- .fix((ind / d0 - .fix(ind / d0)) * d0 - d0 / 2)
  tt <- seq(0, by = 1 / Fe, length.out = N + 1)
  D <- .colon(indpos / Fe, 1 / f0, N / Fe)
  y <- numeric(length(tt))
  for (d in D) y <- y + .gauspuls(tt - d, f0, BW)
  interc <- .xcorr(y, s)
  interc <- interc[N:(2 * N - 1)]
  head <- interc[1:min(.fix(3 * d0 / 2), length(interc))]
  indmax <- which(head == max(head))
  if (all(indmax < d0 / 2)) intercsel <- interc[(indmax[1] + .fix(d0 / 2)):min(N, indmax[1] + .fix(3 * d0 / 2))]
  else intercsel <- interc[max(1, indmax[1] - .fix(d0 / 2)):min(N, indmax[1] + .fix(d0 / 2))]
  if (.fix(seuil * 3 / 2) >= length(intercsel)) .fail(fn, "the correlation segment is too short (COVAREP opens a figure here)")
  length(cvp_picdetect(intercsel, seuil)$ind)
}

# f0 from the first autocorrelation peak; returns f0mes (0 if none) and the range checks
.egg_f0 <- function(ac, fs, f0min, f0max) {
  pk <- cvp_picdetect(ac, 0.5)$ind
  if (!length(pk)) return(list(f0mes = 0, deltat = NA))
  if (ac[max(1, pk[1] - 4)] >= ac[pk[1]]) return(list(f0mes = 0, deltat = NA))
  f0approx <- fs / (pk[1] - 1)
  deltat <- 0.5 / f0approx^2
  indsel <- c(max(1, pk[1] - 2):pk[1], pk[1] + 1, pk[1] + 2)
  tsel <- (indsel - 1) / fs
  ti <- .colon(min(tsel), deltat, max(tsel))
  ai <- cvp_interp1(tsel, ac[indsel], ti, "spline")
  f0mes <- 1 / ti[which.max(ai)]
  if (isTRUE(f0mes >= f0max) || isTRUE(f0mes <= f0min)) f0mes <- 0
  list(f0mes = f0mes, deltat = deltat)
}

#' Open quotient from an EGG signal by decomposition (DECOM)
#'
#' Open quotient of the glottal cycle from the positive and negative parts of the differentiated EGG
#' signal, by their cross-correlation (Henrich et al.). COVAREP quirk, kept: without `f0` the range
#' limits are NaN, so the plausibility check of the estimated f0 never rejects.
#' @param s EGG (differentiated) signal, a short frame.
#' @param fs Sampling rate in Hz.
#' @param f0 `NULL` (estimate), a single f0 in Hz or the range `c(f0min, f0max)`.
#' @param method `"max"` (default), `"first"` or `"last"`: which cross-correlation peak gives the closing instant.
#' @return A list with `Oq` (0 if undetermined), `f0`, and the numbers of closing and opening peaks
#'   (`npicferm`, `npicouver`; -1 if not computed).
#' @export
cvp_decom <- function(s, fs, f0 = NULL, method = NULL) {
  fn <- "decom"
  s <- .signal(s, fn, "s"); fs <- .rate(fs, fn)
  if (is.null(method)) method <- "max"
  if (!method %in% c("max", "first", "last")) .fail(fn, "method must be \"max\", \"first\" or \"last\"")
  if (is.null(f0) || !length(f0)) { f0min <- 80; f0max <- 1500; f0 <- c(NaN, NaN) }
  if (length(f0) == 2) { f0min <- f0[1]; f0max <- f0[2] }
  ep <- s; en <- -s
  ep[s < 0] <- 0; en[s > 0] <- 0
  L <- length(s)
  npicferm <- -1; npicouver <- -1
  if (length(f0) == 1) { f0mes <- f0; deltat <- 0.5 / f0mes^2 }
  else {
    r <- .egg_f0(.xcorr(ep, coeff = TRUE)[L:(2 * L - 1)], fs, f0min, f0max)
    f0mes <- r$f0mes; deltat <- r$deltat
  }
  Oq <- 0
  if (f0mes != 0) {
    npicouver <- cvp_nombredepics(en, f0mes, fs, 0.7, 40)
    interc <- .xcorr(ep, en, coeff = TRUE)[L:(2 * L - 1)]
    pk <- cvp_picdetect(interc, 0.75)
    if (!length(pk$val)) return(list(Oq = 0, f0 = f0mes, npicferm = npicferm, npicouver = npicouver))
    indmaxi <- if (npicouver == 1) pk$ind[which.max(pk$val)]
               else switch(method, max = pk$ind[which.max(pk$val)], first = min(pk$ind), last = max(pk$ind))
    indsel <- c(max(1, indmaxi - 2):indmaxi, indmaxi + 1, indmaxi + 2)
    tsel <- (indsel - 1) / fs
    ti <- .colon(min(tsel), deltat, max(tsel))
    ii <- cvp_interp1(tsel, interc[indsel], ti, "spline")
    Oq <- ti[which.max(ii)] * f0mes
    npicferm <- cvp_nombredepics(ep, f0mes, fs, 0.5, 40)
    if (Oq > 1) Oq <- 0
  }
  list(Oq = Oq, f0 = f0mes, npicferm = npicferm, npicouver = npicouver)
}

#' Open quotient from an EGG signal by thresholding
#'
#' Open quotient of each glottal cycle from the level crossings of the EGG signal (35 %, 50 % or the maximum slope
#' of Howard), averaged over the cycles of the frame.
#' @param s EGG signal, a short frame.
#' @param fs Sampling rate in Hz.
#' @param f0 `NULL` (estimate, range 80 to 1500 Hz), a single f0 or the range `c(f0min, f0max)`.
#' @param method `"35"`, `"50"` or `"howard"`.
#' @return A list with `Oq` (0 if undetermined) and `f0`.
#' @export
cvp_oq_egg <- function(s, fs, f0 = NULL, method) {
  fn <- "oq_egg"
  s <- .signal(s, fn, "s"); fs <- .rate(fs, fn)
  if (!method %in% c("35", "50", "howard")) .fail(fn, "the method '", method, "' is not handled by oq_egg")
  if (is.null(f0) || !length(f0)) { f0min <- 80; f0max <- 1500; f0 <- c(NaN, NaN) }
  else if (length(f0) == 2) { f0min <- f0[1]; f0max <- f0[2] }
  L <- length(s)
  Oq <- 0
  if (length(f0) == 1) f0mes <- f0
  else f0mes <- .egg_f0(.xcorr(s, coeff = TRUE)[L:(2 * L - 1)], fs, f0min, f0max)$f0mes
  if (f0mes != 0) {
    s <- s - mean(s)
    n0 <- .fix(1 / f0mes * fs)
    mx <- cvp_picdetect(s, n0); mn <- cvp_picdetect(-s, n0)
    ind_max <- mx$ind; ind_min <- mn$ind
    if (length(ind_max) > 2 && length(ind_min) > 2) {
      while (length(ind_max) && ind_max[1] <= ind_min[1]) ind_max <- ind_max[-1]
      nlevel <- switch(method, "35" = 0.35, "50" = 0.5, howard = 3 / 7)
      K <- min(length(ind_min) - 1, length(ind_max))
      oq <- numeric(K)
      for (k in seq_len(K)) {
        if (ind_max[k] <= ind_min[k]) { warning(fn, ": ind_max <= ind_min", call. = FALSE); oq[k] <- 0; next }
        ss <- s[ind_min[k]:ind_min[k + 1]]
        thr <- min(ss) + nlevel * (max(ss) - min(ss))
        if (method == "howard") { indf <- which.max(diff(ss)) + 1; tf <- indf / fs }
        else {
          indf <- which(ss >= thr)[1]
          if (indf == 1) tf <- 1 / fs
          else { t2 <- indf / fs; y2 <- ss[indf]; t1 <- (indf - 1) / fs; y1 <- ss[indf - 1]; a <- (y2 - y1) / (t2 - t1); tf <- t2 + (thr - y2) / a }
        }
        indo <- max(which(ss >= thr))
        if (indo == length(ss)) to <- length(ss) / fs
        else { t2 <- indo / fs; y2 <- ss[indo]; t1 <- (indo + 1) / fs; y1 <- ss[indo + 1]; a <- (y2 - y1) / (t2 - t1); to <- t2 + (thr - y2) / a }
        oq[k] <- 1 - (to - tf) * f0mes
      }
      oq <- oq[!(oq > 1 | oq <= 0)]
      Oq <- if (length(oq)) mean(oq) else 0
    }
  }
  list(Oq = Oq, f0 = f0mes)
}

.egg_frames <- function(s, fs) {
  winLen <- 2 * .mround(20 / 1000 * fs / 2) + 1
  winShift <- .mround(5 / 1000 * fs)
  starts <- numeric(0); start <- 1
  while (start + winLen - 1 <= length(s)) { starts <- c(starts, start); start <- start + winShift - 1 }   # COVAREP shifts by winShift - 1
  list(starts = starts, winLen = winLen)
}

#' Open quotient of an EGG signal by DECOM, frame by frame
#'
#' 20 ms frames every 5 ms minus one sample (a COVAREP quirk). With an f0 curve each frame uses the nearest f0.
#' @param s EGG signal.
#' @param fs Sampling rate in Hz.
#' @param f0s `NULL`, or a matrix of times and f0.
#' @param method See `cvp_decom`.
#' @return A list with `Oq`, `f0`, `npicferm`, `npicouver` and the frame centres `atimes` (s).
#' @export
cvp_decom_sig <- function(s, fs, f0s = NULL, method = NULL) {
  fn <- "decom_sig"
  s <- .signal(s, fn, "s"); fs <- .rate(fs, fn)
  if (!is.null(f0s) && !(is.matrix(f0s) && ncol(f0s) > 1)) .fail(fn, "f0s must be NULL or a matrix of times and f0 (COVAREP leaves f0 undefined otherwise)")
  fr <- .egg_frames(s, fs)
  n <- length(fr$starts)
  out <- list(Oq = numeric(n), f0 = numeric(n), npicferm = numeric(n), npicouver = numeric(n), atimes = numeric(n))
  for (k in seq_len(n)) {
    st <- fr$starts[k]; stop <- st + fr$winLen - 1
    out$atimes[k] <- 0.5 * (stop + st) / fs
    f0 <- if (is.null(f0s)) NULL else cvp_interp1(f0s[, 1], f0s[, 2], out$atimes[k], "nearest", extrap = TRUE)
    r <- cvp_decom(s[st:stop], fs, f0, method)
    out$Oq[k] <- r$Oq; out$f0[k] <- r$f0; out$npicferm[k] <- r$npicferm; out$npicouver[k] <- r$npicouver
  }
  out
}

#' Open quotient of an EGG signal by thresholding, frame by frame
#'
#' @inheritParams cvp_decom_sig
#' @param f0 `NULL` or the argument of `cvp_oq_egg`, the same for every frame.
#' @param method `"35"`, `"50"` or `"howard"`.
#' @return A list with `Oq`, `f0` and the frame centres `atimes` (s).
#' @export
cvp_oq_egg_sig <- function(s, fs, f0 = NULL, method) {
  fn <- "oq_egg_sig"
  s <- .signal(s, fn, "s"); fs <- .rate(fs, fn)
  fr <- .egg_frames(s, fs)
  n <- length(fr$starts)
  out <- list(Oq = numeric(n), f0 = numeric(n), atimes = numeric(n))
  for (k in seq_len(n)) {
    st <- fr$starts[k]; stop <- st + fr$winLen - 1
    out$atimes[k] <- 0.5 * (stop + st) / fs
    r <- cvp_oq_egg(s[st:stop], fs, f0, method)
    out$Oq[k] <- r$Oq; out$f0[k] <- r$f0
  }
  out
}
