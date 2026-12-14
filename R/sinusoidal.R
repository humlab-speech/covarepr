# Helpers of COVAREP's sinusoidal/ folder (plan M4.2).

#' Harmonic model spectrum from sinusoidal parameters
#'
#' Builds the full complex spectrum of the harmonic model from the first harmonics
#' (DC first), with the DC and the last harmonic given phase 0 or pi. COVAREP quirk, kept:
#' `hspec2spec` transposes a column with `'`, so the returned spectrum is the complex
#' conjugate of the one built from the amplitudes and phases.
#' @param sins Matrix with rows frequency, amplitude and phase; the DC component first.
#' @param opt List overriding the defaults `nbh = Inf` (number of harmonics), `max_freq = 8000`
#'   (`NULL` or 0 for no limit), `prevpow2 = FALSE` (shorten to a power of two plus one) and
#'   `dc_extrap = 1` (0 keep the DC, 1 use |M(2)|; 2 needs `lin2db`/`db2lin`, which COVAREP lacks).
#' @return Complex vector of length `2 * nharm - 2`.
#' @export
cvp_sin2shm <- function(sins, opt = list()) {
  fn <- "sin2shm"
  if (!is.numeric(sins) || length(dim(sins)) != 2 || nrow(sins) < 3) .fail(fn, "sins must be a numeric matrix with three rows")
  o <- utils::modifyList(list(nbh = Inf, max_freq = 8000, prevpow2 = FALSE, dc_extrap = 1), as.list(opt))
  if (!o$dc_extrap %in% c(0, 1)) .fail(fn, "dc_extrap must be 0 or 1 (2 needs lin2db and db2lin, which COVAREP does not contain)")
  if (!is.null(o$max_freq) && o$max_freq > 0) sins <- sins[, sins[1, ] <= o$max_freq, drop = FALSE]
  sins <- sins[, seq_len(min(ncol(sins), 1 + o$nbh)), drop = FALSE]
  if (o$prevpow2) {
    harmsize <- 2^(ceiling(log2(ncol(sins))) - 1) + 1
    sins <- sins[, seq_len(min(ncol(sins), harmsize)), drop = FALSE]
  }
  if (ncol(sins) < 3) .fail(fn, "need at least three harmonics (DC included)")
  M <- sins[2, ] * exp(1i * sins[3, ])
  n <- length(M)
  M[1] <- sign(Re(M[1])) * Mod(M[1])
  M[n] <- sign(Re(M[n])) * Mod(M[n])
  h <- Conj(M)                                           # hS'
  M <- c(h, Conj(h[(n - 1):2]))
  if (o$dc_extrap == 1) M[1] <- Mod(M[2])
  M
}

#' Signal from sinusoidal parameters
#'
#' Sum of cosines around time 0 (the window is centred), with frequencies, amplitudes
#' and phases in the rows of `sins`.
#' @param sins Matrix with rows frequency (Hz), amplitude and phase (rad).
#' @param fs Sampling rate in Hz.
#' @param winlen Number of samples.
#' @param deriv Only 0 (COVAREP's derivative branch references an undefined variable).
#' @return A list with the signal `s` and the times `t` in seconds.
#' @export
cvp_sin2sig <- function(sins, fs, winlen, deriv = 0) {
  fn <- "sin2sig"
  if (!is.numeric(sins) || length(dim(sins)) != 2 || nrow(sins) < 3) .fail(fn, "sins must be a numeric matrix with three rows")
  fs <- .rate(fs, fn); winlen <- .whole(winlen, fn, "winlen")
  if (winlen < 1) .fail(fn, "winlen must be positive")
  if (!identical(as.double(deriv), 0)) .fail(fn, "deriv = 1 is not available (the .m uses an undefined variable)")
  t <- seq(-(winlen - 1) / 2, by = 1, length.out = winlen) / fs
  A <- cos(2 * pi * (t %o% sins[1, ]) + rep(sins[3, ], each = winlen))
  list(s = as.vector(rowSums(rep(sins[2, ], each = winlen) * A)), t = t)
}

#' Fill leading and trailing NaN with the nearest valid value
#' @param x Numeric vector.
#' @return `x` with NaN at the ends replaced; interior NaN are kept.
#' @export
cvp_interp1_extrapbounds <- function(x) {
  x <- .signal(x, "interp1_extrapbounds", "x")
  ok <- which(!is.na(x))
  if (!length(ok)) return(x)
  if (is.na(x[1])) x[seq_len(ok[1] - 1)] <- x[ok[1]]
  n <- length(x)
  if (is.na(x[n])) x[(ok[length(ok)] + 1):n] <- x[ok[length(ok)]]
  x
}

#' Bandwidth of the main lobe of a window
#'
#' Finds the first zero crossing of the real part of the delay-compensated window spectrum
#' (a minimum of its Fourier sum, searched with `fminbnd`).
#' @param win Window (vector).
#' @param fs Sampling rate in Hz.
#' @return Bandwidth in Hz.
#' @export
cvp_mainlobebw <- function(win, fs) cvp_mainlobebw_raw(.signal(win, "mainlobebw", "win"), .rate(fs, "mainlobebw"))

#' Analysis window length around an f0 value
#'
#' Iterates the window length (`win_durnbper` periods, or the least-squares minimum) until the lowest f0
#' inside the window no longer lowers it.
#' @param f0s Matrix with times and f0 values in two columns.
#' @param fs Sampling rate in Hz.
#' @param ind Row of `f0s` (1-based) at the window centre.
#' @param opt List with `win_durnbper`, `use_ls`, `fquasiharm` and `win_ls_marg`.
#' @return Odd window length in samples.
#' @export
cvp_get_optimal_winlen <- function(f0s, fs, ind, opt) {
  fn <- "get_optimal_winlen"
  if (!is.numeric(f0s) || length(dim(f0s)) != 2 || ncol(f0s) < 2) .fail(fn, "f0s must be a numeric matrix with two columns")
  fs <- .rate(fs, fn); ind <- .whole(ind, fn, "ind")
  if (ind < 1 || ind > nrow(f0s)) .fail(fn, "ind is outside f0s")
  if (!is.list(opt) || is.null(opt$win_durnbper)) .fail(fn, "opt needs win_durnbper")
  use_ls <- isTRUE(opt$use_ls); quasi <- isTRUE(opt$fquasiharm)
  marg <- if (is.null(opt$win_ls_marg)) 0 else opt$win_ls_marg
  winf0 <- f0s[ind, 2]
  prevf0 <- Inf
  while (winf0 < prevf0) {
    prevf0 <- winf0
    Hm <- floor((0.5 * fs - 0.5 * winf0) / winf0)
    winlen <- .mround(opt$win_durnbper * fs / winf0)
    if (use_ls) winlen <- max(winlen, .mround((if (quasi) 4 else 2) * (1 + marg) * Hm))
    winlen <- ceiling(winlen / 2) * 2 + 1
    h <- (winlen - 1) / (fs * 2)
    is <- which(f0s[, 1] >= f0s[ind, 1] - h & f0s[, 1] <= f0s[ind, 1] + h)
    is <- c(is[1] - 1, is, is[length(is)] + 1)
    is <- is[is >= 1 & is <= nrow(f0s)]
    winf0 <- min(f0s[is, 2])
  }
  winlen
}

#' Rd estimate from sinusoidal frames (MSP)
#'
#' For each frame builds the harmonic model (`cvp_sin2shm`), divides out the LF model spectrum for
#' a trial Rd and measures the phase-distortion deviation of the minimum-phase-removed residual;
#' Rd (0.3 to 2.5) minimises it, by Brent's method or a grid of 0.1. The progress bar and the
#' unimplemented `gmodel = 2` are not ported.
#' @param frames A list of frames, each a list with `t`, `f0` (Hz) and `sins` (rows frequency,
#'   amplitude, phase; DC first).
#' @param fs Sampling rate in Hz.
#' @param opt List with `search_method` (1 grid, 2 Brent; default 2).
#' @return Matrix with one row per frame: time, Rd and a quality `1 - sqrt(err) / pi`.
#' @export
cvp_rd_msp <- function(frames, fs, opt = list()) {
  fn <- "rd_msp"
  fs <- .rate(fs, fn)
  o <- utils::modifyList(list(gmodel = 1, search_method = 2), as.list(opt))
  if (!is.list(frames) || !length(frames) || !all(vapply(frames, function(x)
    is.list(x) && is.numeric(x$t) && is.numeric(x$f0) && is.numeric(x$sins) && length(dim(x$sins)) == 2 && nrow(x$sins) >= 3, TRUE)))
    .fail(fn, "frames must be a list of lists with t, f0 and a 3-row sins matrix")
  if (!o$search_method %in% 1:2) .fail(fn, "search_method must be 1 or 2")
  rds <- matrix(NA_real_, length(frames), 3)
  for (n in seq_along(frames)) {
    fr <- frames[[n]]
    rds[n, 1] <- fr$t
    M <- cvp_sin2shm(fr$sins, list(nbh = ncol(fr$sins)))
    M <- M[seq_len(length(M) / 2 + 1)]
    if (length(M) < 9) warning(fn, ": the order of the harmonic model is too low for a reliable Rd estimate (is the f0 estimate too high for the sampling rate?)", call. = FALSE)
    r <- cvp_rd_msp_frame_raw(M, fs, fr$f0, as.integer(o$search_method))
    rds[n, 2] <- r[1]
    rds[n, 3] <- 1 - sqrt(r[2]) / pi
  }
  rds
}

#' Peak frequency and amplitude by parabolic interpolation of the log spectrum
#'
#' @param S Complex spectrum (full length).
#' @param fs Sampling rate in Hz.
#' @param index Bin (1-based) of the peak.
#' @param zp Optional zero-padding factor for the Abe and Smith bias correction.
#' @param wintype Window of the correction; only `2` (Hann). Needed when `zp` is given.
#' @return A list with `freq` (Hz), `amp` (linear) and the parabola `p`. COVAREP quirk, kept: at the first
#'   and last bin `freq` is the bin index itself and `amp` the log amplitude, and `p` is `NULL`.
#' @export
cvp_spec_fit_freq_amp <- function(S, fs, index, zp = NULL, wintype = NULL) {
  fn <- "spec_fit_freq_amp"
  S <- .cplx_vec(S, fn, "S"); fs <- .rate(fs, fn); index <- .number(index, fn, "index")
  n <- length(S)
  if (index <= 1) return(list(freq = index, amp = log(Mod(S[1])), p = NULL))
  if (index >= n) return(list(freq = index, amp = log(Mod(S[n])), p = NULL))
  if (index != trunc(index)) .fail(fn, "index must be a whole number")
  y1 <- log(Mod(S[index - 1])); y2 <- log(Mod(S[index])); y3 <- log(Mod(S[index + 1]))
  A <- (y3 - y2) / 2 + (y1 - y2) / 2
  B <- -(y1 - y2 - A)
  C <- y1 - A + B
  p <- c(A, B, C)
  di <- -p[2] / (2 * p[1])
  logamp <- p[1] * di * di + p[2] * di + p[3]
  if (!is.null(zp)) {
    zp <- .number(zp, fn, "zp")
    if (is.null(wintype) || .number(wintype, fn, "wintype") != 2) .fail(fn, "unknown correction terms for the given window for Abe & Smith corrections (wintype must be 2, Hann)")
    c0 <- 0.247560; c1 <- 0.084372; c2 <- -0.090608; c3 <- -0.055781
    delta <- di
    ksi <- c0 * zp^(-2) + c1 * zp^(-4)
    di <- delta + ksi * (delta - 0.5) * (delta + 0.5) * delta
    ita <- c2 * zp^(-4) + c3 * zp^(-6)
    logamp <- logamp + ita * di^2
  }
  list(freq = (index + di - 1) * (fs / n), amp = exp(logamp), p = p)
}

.sins_phase <- function(S, fs, freqs) {
  n <- length(S)
  Fb <- fs * (0:(n / 2)) / n
  cvp_wrap(cvp_interp1q(Fb, cvp_unwrap(Arg(S[1:(n / 2 + 1)])), as.double(freqs)))
}
.sins_dc <- function(S) c(0, Mod(S[1]), Arg(S[1]), 0, as.numeric(Mod(S[1]) > Mod(S[2])))

#' Sinusoidal parameters from the peaks of a spectrum
#'
#' Rows of the result: frequency (Hz), amplitude, phase, harmonic number (0 here) and a
#' flag (1: from a spectral peak); column 1 is the DC component.
#' @param S Complex spectrum, even length.
#' @param fs Sampling rate in Hz.
#' @param zp,wintype Optional bias correction, see `cvp_spec_fit_freq_amp`.
#' @return A 5-row matrix, DC first.
#' @export
cvp_spec_getsins <- function(S, fs, zp = NULL, wintype = NULL) {
  fn <- "spec_getsins"
  S <- .cplx_vec(S, fn, "S"); fs <- .rate(fs, fn)
  n <- length(S)
  if (n < 4 || n %% 2 != 0) .fail(fn, "S must have an even length of at least 4")
  idx <- cvp_v_findpeaks(Mod(S[1:(n %/% 2)]))$k
  sins <- matrix(0, 5, length(idx))
  for (k in seq_along(idx)) {
    r <- cvp_spec_fit_freq_amp(S, fs, idx[k], zp, wintype)
    sins[1, k] <- r$freq; sins[2, k] <- r$amp
  }
  sins[5, ] <- 1
  if (length(idx)) sins[3, ] <- .sins_phase(S, fs, sins[1, ])
  cbind(.sins_dc(S), sins)
}

#' Sinusoidal parameters of a harmonic spectrum with a known f0
#'
#' Samples the spectrum at the harmonics of `f0`; harmonics within half an f0 of a (quadratically
#' interpolated) spectral peak take the peak's frequency and amplitude and a flag of 1. Rows:
#' frequency, amplitude, phase, harmonic number, flag; column 1 is the DC component.
#' @param S Complex spectrum, even length.
#' @param fs Sampling rate in Hz.
#' @param f0 Fundamental frequency in Hz.
#' @param max_h Largest harmonic number (default: all below Nyquist).
#' @return A 5-row matrix, DC first.
#' @export
cvp_spec_getsins_f0 <- function(S, fs, f0, max_h = NULL) {
  fn <- "spec_getsins_f0"
  S <- .cplx_vec(S, fn, "S"); fs <- .rate(fs, fn); f0 <- .number(f0, fn, "f0")
  n <- length(S)
  if (n < 4 || n %% 2 != 0 || !(f0 > 0)) .fail(fn, "S must have an even length of at least 4 and f0 must be positive")
  top <- (fs / 2 - f0 / 2) / f0
  max_h <- if (is.null(max_h)) .mround(top) else min(.number(max_h, fn, "max_h"), floor(top))
  if (max_h < 1) .fail(fn, "no harmonic below Nyquist")
  step <- n * f0 / fs
  sins <- matrix(0, 5, max_h)
  sins[1, ] <- step * seq_len(max_h)
  ii <- 1 + .mround(sins[1, ])
  if (any(ii > n)) .fail(fn, "a harmonic lies beyond the spectrum")
  sins[2, ] <- Mod(S[ii])
  pk <- cvp_v_findpeaks(log(Mod(S[1:(n / 2 + 1)])), quadratic = TRUE)
  k <- pk$k; v <- pk$v
  if (length(k) >= 1) {
    D <- abs(outer(k, 1 + sins[1, ], "-"))
    mi <- apply(D, 2, which.min)
    mind <- D[cbind(mi, seq_len(max_h))]
    idx <- mind < step / 2
    sins[1, idx] <- k[mi[idx]] - 1
    sins[2, idx] <- exp(v[mi[idx]])
    sins[5, idx] <- 1
  }
  sins[1, ] <- (fs / n) * sins[1, ]
  sins[3, ] <- .sins_phase(S, fs, sins[1, ])
  sins[4, ] <- seq_len(max_h)
  cbind(.sins_dc(S), sins)
}
