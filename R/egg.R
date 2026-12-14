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
#' @family EGG analysis
#' @keywords internal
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
#' @family EGG analysis
#' @keywords internal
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
  head <- interc[seq_len(min(.fix(3 * d0 / 2), length(interc)))]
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
#'
#' Based on \insertCite{Henrich2004;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param s EGG (differentiated) signal, a short frame.
#' @param fs Sampling rate in Hz.
#' @param f0 `NULL` (estimate), a single f0 in Hz or the range `c(f0min, f0max)`.
#' @param method `"max"` (default), `"first"` or `"last"`: which cross-correlation peak gives the closing instant.
#' @return A list with `Oq` (0 if undetermined), `f0`, and the numbers of closing and opening peaks
#'   (`npicferm`, `npicouver`; -1 if not computed).
#' @family EGG analysis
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
#'
#' Based on \insertCite{Henrich2004;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param s EGG signal, a short frame.
#' @param fs Sampling rate in Hz.
#' @param f0 `NULL` (estimate, range 80 to 1500 Hz), a single f0 or the range `c(f0min, f0max)`.
#' @param method `"35"`, `"50"` or `"howard"`.
#' @return A list with `Oq` (0 if undetermined) and `f0`.
#' @family EGG analysis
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
#' @family EGG analysis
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
#' @family EGG analysis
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

# ---- peakdet (Henrich et al.): closing and opening peaks of the differentiated EGG signal -------------------------

#' Smoothing of the differentiated EGG signal
#'
#' Triangular smoothing mask of half-width `C_SMOO + 1`, `conv(.., 'same')`, scaled by `2 * C_SMOO`.
#' @param dSIG Vector.
#' @param C_SMOO Smoothing step (positive whole number).
#' @return Vector as long as `dSIG`.
#' @family EGG analysis
#' @keywords internal
#' @export
cvp_smoo <- function(dSIG, C_SMOO) {
  fn <- "smoo"
  dSIG <- .signal(dSIG, fn, "dSIG"); C <- .whole(C_SMOO, fn, "C_SMOO")
  if (C < 1) .fail(fn, "C_SMOO must be positive")
  mask <- c(1:(C + 1), C:1) / C
  n <- length(dSIG); lm <- length(mask)
  full <- numeric(n + lm - 1)
  for (j in seq_len(lm)) full[j:(j + n - 1)] <- full[j:(j + n - 1)] + mask[j] * dSIG
  full[(C + 1):(C + n)] / (2 * C)
}

#' Rising and falling edges of the peaks above a threshold
#'
#' @param dSIG Vector.
#' @param thresh Threshold.
#' @return Two-column matrix of the first and last sample (1-based) of each excursion above `thresh`.
#'   An error if there is none (COVAREP draws a figure there).
#' @family EGG analysis
#' @export
cvp_rim <- function(dSIG, thresh) {
  fn <- "rim"
  dSIG <- .signal(dSIG, fn, "dSIG"); thresh <- .number(thresh, fn, "thresh")
  n <- length(dSIG)
  L <- integer(0); R <- integer(0)
  for (i in seq_len(max(n - 2, 0)) + 1) {
    a <- dSIG[i - 1]; b <- dSIG[i]; c <- dSIG[i + 1]
    if (a <= thresh && b <= thresh && c > thresh) L <- c(L, i)
    if (a > thresh && b <= thresh && c <= thresh) R <- c(R, i)
  }
  if (!length(L) && !length(R)) .fail(fn, "no single peak has been detected in the relevant portion of the signal (check the F0 ceiling)")
  m <- max(length(L), length(R))
  rims <- cbind(c(L, numeric(m - length(L))), c(R, numeric(m - length(R))))
  if (rims[1, 1] > rims[1, 2]) {
    if (m > 1) rims[1:(m - 1), 2] <- rims[2:m, 2]
    rims <- rims[seq_len(m - 1), , drop = FALSE]
  }
  if (!nrow(rims)) .fail(fn, "no complete peak (COVAREP indexes an empty matrix here)")
  if (rims[nrow(rims), 2] == 0) rims <- rims[seq_len(nrow(rims) - 1), , drop = FALSE]
  if (!nrow(rims)) .fail(fn, "no complete peak (COVAREP indexes an empty matrix here)")
  if (rims[1, 1] == 0) rims[1, 1] <- 1
  rims
}

#' Closing peak edges of a differentiated EGG signal
#'
#' @param dSIG Differentiated (and smoothed) signal.
#' @param COEF Four numbers: sampling rate, smoothing step, `toggle` (1: threshold from the largest opening peak) and the fixed threshold.
#' @return Matrix as `cvp_rim`.
#' @family EGG analysis
#' @export
cvp_cro <- function(dSIG, COEF) {
  fn <- "CRO"
  dSIG <- .signal(dSIG, fn, "dSIG")
  if (!is.numeric(COEF) || length(COEF) < 4) .fail(fn, "COEF needs four numbers")
  if (COEF[3] == 1) {
    thresh <- -min(dSIG)
    if (thresh > max(dSIG) / 12) thresh <- max(dSIG) / 12
  } else thresh <- COEF[4]
  cvp_rim(dSIG, thresh)
}

.peakshape <- function(dREI, method, propthresh) {
  PA <- max(dREI); I <- which.max(dREI)
  dd <- diff(dREI)
  pv <- integer(0)
  for (i in seq_len(max(length(dd) - 1, 0))) if (dd[i] > 0 && dd[i + 1] < 0 && dREI[i + 1] / PA > propthresh) pv <- c(pv, i + 1)
  valid <- 0
  nop <- length(pv)
  if (length(pv) > 1) {
    irel <- which.max(dREI[pv]); PA <- dREI[pv][irel]
    pv <- pv[-irel]
    if (method == 1) { I <- pv[1]; PA <- dREI[I] }
    else if (method == 2) { I <- pv[length(pv)]; PA <- dREI[I] }
    else if (method == 3) {
      w <- 1
      for (i in seq_along(pv)) {
        dist <- pv[i] - I
        ar <- dREI[pv[i]] / PA
        dist <- (dist / 2) * ar / w
        w <- w + ar
        I <- I + dist
      }
    } else if (method == 4) valid <- 2
  } else { PA <- max(dREI); I <- which.max(dREI) }
  list(I = I, PA = PA, valid = valid, numberofpeaks = nop)
}

#' Closing instants (GCI) from the closing-peak edges
#'
#' For each peak interval the signal is resampled `resampC` times (spline) and differentiated; the peak position is
#' picked among several peaks by `method` (0 highest, 1 first, 2 last, 3 barycentre, 4 flag for exclusion).
#' @param SIG EGG signal.
#' @param rims Matrix from `cvp_cro`, or `NULL`.
#' @param resampC Resampling factor.
#' @param Ts Sampling period in seconds.
#' @param method Peak selection method.
#' @param propthresh Relative height for a secondary peak to count.
#' @return A list: `TGEI` (columns sample position, amplitude, time in s), `valid` (2 if the cycle is flagged by method 4).
#' @family EGG analysis
#' @keywords internal
#' @export
cvp_ampos <- function(SIG, rims, resampC, Ts, method, propthresh) {
  fn <- "AMPOS"
  SIG <- .signal(SIG, fn, "SIG")
  if (is.null(rims) || !nrow(rims)) return(list(TGEI = matrix(numeric(0), 0, 3), valid = numeric(0)))
  n <- nrow(rims)
  TGEI <- matrix(0, n, 3); valid <- numeric(n)
  for (z in seq_len(n)) {
    peak <- SIG[rims[z, 1]:rims[z, 2]]
    LP <- rims[z, 2] - rims[z, 1] + 1
    REI <- if (resampC > 1) cvp_interp1(as.double(seq_len(LP)), peak, seq_len(resampC * LP) / resampC, "spline") else peak
    dREI <- resampC * diff(REI)
    ps <- .peakshape(dREI, method, propthresh)
    TGEI[z, 1] <- ps$I / resampC + rims[z, 1]
    TGEI[z, 2] <- ps$PA
    valid[z] <- ps$valid
    TGEI[z, 3] <- TGEI[z, 1] * Ts
  }
  list(TGEI = TGEI, valid = valid)
}

#' Flag closing peaks closer than the F0 ceiling allows
#'
#' @param TGEI Matrix from `cvp_ampos`.
#' @param maxF F0 ceiling in Hz.
#' @return Codes per peak: 0 single, 1 first of a multiple closing, 2 middle, 3 last.
#' @family EGG analysis
#' @keywords internal
#' @export
cvp_detectmult <- function(TGEI, maxF) {
  n <- nrow(TGEI)
  dp <- numeric(n)
  if (n > 1) for (z in seq_len(n - 1)) {
    if (1 / (TGEI[z + 1, 3] - TGEI[z, 3]) > maxF) {
      if (z == 1) { dp[z] <- 1; dp[z + 1] <- 3 }
      else if (dp[z - 1] %in% c(0, 3)) { dp[z] <- 1; dp[z + 1] <- 3 }
      else if (dp[z - 1] %in% c(1, 2)) { dp[z] <- 2; dp[z + 1] <- 3 }
    }
  }
  dp
}

#' Merge multiple closing peaks of a cycle into one
#'
#' @param TGEI Matrix from `cvp_ampos`.
#' @param doublepeaks Codes from `cvp_detectmult`.
#' @param method Selection method (0 highest, 1 first, 2 last, 3 barycentre). Method 4 only works when a previous
#'   cycle left a selection behind (as in COVAREP, which then reuses it); otherwise it is an error.
#' @return A list with `simppeak` (columns time in s, amplitude) and `BUND`, the number of peaks merged per multiple cycle.
#' @family EGG analysis
#' @keywords internal
#' @export
cvp_simp <- function(TGEI, doublepeaks, method) {
  fn <- "simp"
  n <- nrow(TGEI)
  simp <- matrix(0, 0, 2); BUND <- numeric(0)
  sel <- NULL
  i <- 1
  while (i <= n) {
    if (doublepeaks[i] == 0) { simp <- rbind(simp, c(TGEI[i, 3], TGEI[i, 2])); i <- i + 1 }
    else if (doublepeaks[i] == 1) {
      PG <- matrix(0, 0, 2); inloop <- TRUE
      while (inloop) {
        if (i > n) .fail(fn, "a multiple closing is not terminated")
        if (doublepeaks[i] %in% c(1, 2)) { PG <- rbind(PG, c(TGEI[i, 3], TGEI[i, 2])); i <- i + 1 }
        else if (doublepeaks[i] == 3) { PG <- rbind(PG, c(TGEI[i, 3], TGEI[i, 2])); inloop <- FALSE; i <- i + 1 }
        else if (doublepeaks[i] == 0) inloop <- FALSE
        else .fail(fn, "inconsistent multiple-closing codes")
      }
      nb <- nrow(PG)
      if (method == 0) { h <- which.max(PG[, 2]); sel <- c(PG[h, 1], PG[h, 2]) }
      else if (method == 1) sel <- PG[1, ]
      else if (method == 2) sel <- PG[nrow(PG), ]
      else if (method == 3) {
        im <- which.max(PG[, 2]); PA <- PG[im, 2]; TIM <- PG[im, 1]
        PG <- PG[-im, , drop = FALSE]
        w <- 1
        for (k in seq_len(nrow(PG))) {
          dist <- PG[k, 1] - TIM
          ar <- PG[k, 2] / PA
          dist <- (dist / 2) * ar / w
          w <- w + ar
          TIM <- TIM + dist
        }
        sel <- c(TIM, PA)
      } else if (is.null(sel)) .fail(fn, "method ", method, " selects no peak (COVAREP's variable `selectedpeak` is undefined)")
      simp <- rbind(simp, sel)
      BUND <- c(BUND, nb)
    } else .fail(fn, "inconsistent multiple-closing codes")
  }
  list(simppeak = unname(simp), BUND = BUND)
}

.egg_op <- function(simppeak, SIG, dSIG, COEF, Ts, method) {
  Oq <- Oqval <- DEOPA <- numeric(0); goodperiods <- matrix(0, 0, 2)
  if (!is.null(simppeak) && nrow(simppeak) > 1) {
    n <- nrow(simppeak) - 1
    goodperiods <- cbind(.mround(simppeak[1:n, 1] * (1 / Ts)), .mround(simppeak[2:(n + 1), 1] * (1 / Ts)))
    Oq <- DEOPA <- Oqval <- numeric(n)
    for (i in seq_len(n)) {
      seg <- dSIG[.mround(goodperiods[i, 1]):.mround(goodperiods[i, 2])]
      DEOPA[i] <- min(seg)
      GOI <- which.min(seg) + goodperiods[i, 1]
      Oq[i] <- 100 * ((goodperiods[i, 2] - GOI) / (goodperiods[i, 2] - goodperiods[i, 1]))
    }
    for (i in seq_len(n)) {
      BE <- goodperiods[i, 1]; EN <- goodperiods[i, 2]
      dx <- -dSIG[BE:EN]
      L <- length(dx)
      if (L > 16) { dx[1:8] <- 0; dx[(L - 7):L] <- 0 }
      sx <- -SIG[BE:EN]
      co <- COEF; co[3] <- 0; co[4] <- 0.70 * max(dx)
      rimsO <- cvp_cro(dx, co)
      am <- cvp_ampos(sx, rimsO, 1, Ts, method, 0.7)
      maxF <- 1 / ((goodperiods[i, 2] - goodperiods[i, 1]) / 5)
      dp <- cvp_detectmult(am$TGEI, maxF)
      sp <- cvp_simp(am$TGEI, dp, method)$simppeak
      if (nrow(sp) == 1) {
        idx <- sp[1, 1] * (1 / Ts)
        Oqval[i] <- 100 * (((goodperiods[i, 2] - goodperiods[i, 1]) - idx) / (goodperiods[i, 2] - goodperiods[i, 1]))
      } else Oqval[i] <- 0
    }
  }
  list(Oq = Oq, Oqval = Oqval, DEOPA = DEOPA, goodperiods = goodperiods)
}

#' Open quotient of each glottal cycle from an EGG signal (PEAKDET)
#'
#' The closing instants are the peaks of the smoothed differentiated EGG signal; the opening instants the minima of
#' the derivative or the opening peaks. Henrich et al.'s `peakdet` returns for each cycle the closing times, the f0, the
#' closing amplitude and open quotients by the derivative (`Oq`, `OqS` smoothed) and by the opening-peak
#' method (`Oqval`, `OqvalS`).
#'
#' Based on \insertCite{Mazaudon2008,Michaud2004final,Michaud2004decpa;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param SIG EGG signal (vector).
#' @param FS Sampling rate in Hz.
#' @param F0 F0 ceiling in Hz used to detect double closing peaks (e.g. 500).
#' @param smoothingstep Smoothing of the derivative (0 none; 1 to 3).
#' @param Method Handling of multiple closing peaks: 0 highest, 1 first, 2 last, 3 barycentre.
#' @return A list with `results` (one row per cycle: start and end time of the cycle in s, f0, closing amplitude, `Oq`, the
#'   smoothed minimum derivative, `OqS`, `Oqval`, `OqvalS`), the smoothed derivative `SdSIG`, `SIG` and the derivative `dSIG`.
#' @family EGG analysis
#' @keywords internal
#' @export
cvp_peakdet <- function(SIG, FS, F0, smoothingstep, Method) {
  fn <- "peakdet"
  SIG <- .signal(SIG, fn, "SIG"); FS <- .rate(FS, fn); F0 <- .number(F0, fn, "F0")
  smoothingstep <- .whole(smoothingstep, fn, "smoothingstep"); Method <- .whole(Method, fn, "Method")
  if (length(SIG) < 4 || smoothingstep < 0) .fail(fn, "need at least four samples and a non-negative smoothing step")
  COEF <- c(FS, smoothingstep, 1, 0)
  Ts <- 1 / FS
  resampC <- 100; propthresh <- 0.1
  dSIG <- diff(SIG)
  SdSIG <- if (smoothingstep > 0) cvp_smoo(dSIG, smoothingstep) else dSIG
  rims <- cvp_cro(SdSIG, COEF)
  am <- cvp_ampos(SIG, rims, resampC, Ts, Method, propthresh)
  dp <- cvp_detectmult(am$TGEI, F0)
  sp <- cvp_simp(am$TGEI, dp, Method)$simppeak
  Fo <- if (nrow(sp) > 1) 1 / diff(sp[, 1]) else numeric(0)
  op <- .egg_op(sp, SIG, dSIG, COEF, Ts, Method)
  ops <- .egg_op(sp, SIG, SdSIG, COEF, Ts, Method)
  res <- matrix(0, 0, 9)
  if (length(Fo)) {
    k <- seq_along(Fo)
    res <- cbind(sp[k, 1], sp[k + 1, 1], Fo, sp[k, 2], op$Oq[k], ops$DEOPA[k], ops$Oq[k], op$Oqval[k], ops$Oqval[k])
    ld <- nrow(res)
    if (ld > 1 && all(res[ld, ] == res[ld - 1, ])) res <- res[seq_len(ld - 1), , drop = FALSE]
  }
  list(results = unname(res), SdSIG = SdSIG, SIG = SIG, dSIG = dSIG)
}

#' Clean the last line of a result sheet
#'
#' Zeroes the last non-zero line of `datasheet` when it repeats the one before (by its first column).
#' @param datasheet Numeric matrix.
#' @return The matrix, with that line set to 0.
#' @family EGG analysis
#' @keywords internal
#' @export
cvp_trimmer <- function(datasheet) {
  if (!is.numeric(datasheet) || length(dim(datasheet)) != 2) .fail("trimmer", "datasheet must be a numeric matrix")
  a <- sum(datasheet[, 1] != 0)
  if (a > 1 && datasheet[a, 1] == datasheet[a - 1, 1]) datasheet[a, ] <- 0
  datasheet
}
