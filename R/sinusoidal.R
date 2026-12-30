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
#' @family sinusoidal modelling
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
  M[1] <- sign(Re(M[1])) * .fd_abs(M[1])
  M[n] <- sign(Re(M[n])) * .fd_abs(M[n])
  h <- Conj(M)                                           # hS'
  M <- c(h, Conj(h[(n - 1):2]))
  if (o$dc_extrap == 1) M[1] <- .fd_abs(M[2])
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
#' @family sinusoidal modelling
#' @export
cvp_sin2sig <- function(sins, fs, winlen, deriv = 0) {
  fn <- "sin2sig"
  if (!is.numeric(sins) || length(dim(sins)) != 2 || nrow(sins) < 3) .fail(fn, "sins must be a numeric matrix with three rows")
  fs <- .rate(fs, fn); winlen <- .whole(winlen, fn, "winlen")
  if (winlen < 1) .fail(fn, "winlen must be positive")
  if (!identical(as.double(deriv), 0)) .fail(fn, "deriv = 1 is not available (the .m uses an undefined variable)")
  t <- seq(-(winlen - 1) / 2, by = 1, length.out = winlen) / fs
  A <- .fd_cos(2 * pi * (t %o% sins[1, ]) + rep(sins[3, ], each = winlen))
  list(s = as.vector(rowSums(rep(sins[2, ], each = winlen) * A)), t = t)
}

#' Fill leading and trailing NaN with the nearest valid value
#' @param x Numeric vector.
#' @return `x` with NaN at the ends replaced; interior NaN are kept.
#' @family sinusoidal modelling
#' @keywords internal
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
#' @family sinusoidal modelling
#' @keywords internal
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
#' @family sinusoidal modelling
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
#'
#' Based on \insertCite{Fant1995,Fant1985,Degottex2011phasemin,Degottex2011phasedist,Degottex2010thesis;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param frames A list of frames, each a list with `t`, `f0` (Hz) and `sins` (rows frequency,
#'   amplitude, phase; DC first).
#' @param fs Sampling rate in Hz.
#' @param opt List with `search_method` (1 grid, 2 Brent; default 2).
#' @return Matrix with one row per frame: time, Rd and a quality `1 - sqrt(err) / pi`.
#' @family sinusoidal modelling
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
#' @family sinusoidal modelling
#' @export
cvp_spec_fit_freq_amp <- function(S, fs, index, zp = NULL, wintype = NULL) {
  fn <- "spec_fit_freq_amp"
  S <- .cplx_vec(S, fn, "S"); fs <- .rate(fs, fn); index <- .number(index, fn, "index")
  n <- length(S)
  if (index <= 1) return(list(freq = index, amp = .fd_log(.fd_abs(S[1])), p = NULL))
  if (index >= n) return(list(freq = index, amp = .fd_log(.fd_abs(S[n])), p = NULL))
  if (index != trunc(index)) .fail(fn, "index must be a whole number")
  y1 <- .fd_log(.fd_abs(S[index - 1])); y2 <- .fd_log(.fd_abs(S[index])); y3 <- .fd_log(.fd_abs(S[index + 1]))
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
  list(freq = (index + di - 1) * (fs / n), amp = .fd_exp(logamp), p = p)
}

.sins_phase <- function(S, fs, freqs) {
  n <- length(S)
  Fb <- fs * (0:(n / 2)) / n
  cvp_wrap(cvp_interp1q(Fb, cvp_unwrap(.fd_arg(S[1:(n / 2 + 1)])), as.double(freqs)))
}
.sins_dc <- function(S) c(0, .fd_abs(S[1]), .fd_arg(S[1]), 0, as.numeric(.fd_abs(S[1]) > .fd_abs(S[2])))

#' Sinusoidal parameters from the peaks of a spectrum
#'
#' Rows of the result: frequency (Hz), amplitude, phase, harmonic number (0 here) and a
#' flag (1: from a spectral peak); column 1 is the DC component.
#' @param S Complex spectrum, even length.
#' @param fs Sampling rate in Hz.
#' @param zp,wintype Optional bias correction, see `cvp_spec_fit_freq_amp`.
#' @return A 5-row matrix, DC first.
#' @family sinusoidal modelling
#' @export
cvp_spec_getsins <- function(S, fs, zp = NULL, wintype = NULL) {
  fn <- "spec_getsins"
  S <- .cplx_vec(S, fn, "S"); fs <- .rate(fs, fn)
  n <- length(S)
  if (n < 4 || n %% 2 != 0) .fail(fn, "S must have an even length of at least 4")
  idx <- cvp_v_findpeaks(.fd_abs(S[1:(n %/% 2)]))$k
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
#' @family sinusoidal modelling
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
  sins[2, ] <- .fd_abs(S[ii])
  pk <- cvp_v_findpeaks(.fd_log(.fd_abs(S[1:(n / 2 + 1)])), quadratic = TRUE)
  k <- pk$k; v <- pk$v
  if (length(k) >= 1) {
    tgt <- 1 + sins[1, ]
    mi <- cvp_nearest_first_raw(k, tgt)            # which.min(abs(k - tgt[h])) for each harmonic h
    mind <- abs(k[mi] - tgt)
    idx <- mind < step / 2
    sins[1, idx] <- k[mi[idx]] - 1
    sins[2, idx] <- .fd_exp(v[mi[idx]])
    sins[5, idx] <- 1
  }
  sins[1, ] <- (fs / n) * sins[1, ]
  sins[3, ] <- .sins_phase(S, fs, sins[1, ])
  sins[4, ] <- seq_len(max_h)
  cbind(.sins_dc(S), sins)
}

.winfn <- function(w, n, fn) {
  if (is.function(w)) return(as.vector(w(n)))
  switch(as.character(w), blackman = cvp_blackman(n), hamming = cvp_hamming(n), hann = cvp_hann(n), hanning = cvp_hanning(n),
         .fail(fn, "win_fn must be \"blackman\", \"hamming\", \"hann\", \"hanning\" or a function of the length"))
}
.winnorm <- function(win, normstr) {
  if (is.null(normstr) || !nzchar(normstr)) return(win)
  win / eval(parse(text = normstr), list(win = win, sum = .msum_vec))
}
# sum() for normstr: MATLAB's summation order (cvp::sum) for a plain numeric vector, base::sum otherwise
.msum_vec <- function(x, ...) {
  if (...length() || !is.numeric(x) || !is.null(dim(x))) return(base::sum(x, ...))
  cvp_sum_raw(as.double(x))
}

#' Sinusoidal analysis
#'
#' Analyses a signal frame by frame (centres at `f0s[, 1]`) with a window of a few periods: by least
#' squares on a harmonic or quasi-harmonic (or adaptive harmonic) basis, or by picking the peaks of
#' the windowed spectrum. Optionally resynthesises by overlap-add. The `fmapin`/`fmapout` entries,
#' the progress bar, `debug` output and the spectrogram plot are not ported.
#'
#' Based on \insertCite{McAulay1986,Stylianou1996,Pantazis2010iter,Pantazis2010am,Degottex2013ahm;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param wav Signal (vector).
#' @param fs Sampling rate in Hz.
#' @param f0s Matrix: analysis times in column 1, f0 in column 2 (a single column of times
#'   allows only the non-harmonic peak picking).
#' @param opt List overriding the defaults: `win_durf0sync = TRUE`, `win_durnbper = 3`,
#'   `win_dur = 0.03`, `win_fn = "blackman"` (or "hamming", "hann", "hanning", or a function of the
#'   length), `win_dropoutside = TRUE`, `fharmonic = TRUE`, `fquasiharm = FALSE`, `fadapted = FALSE`,
#'   `use_ls = TRUE`, `win_ls_marg = 0.1`, `normstr = "sum(win)"` (R expression in `win`), `dftlen = NULL`,
#'   `osf = 2`, `frames_keepspec = FALSE`, `funique = TRUE`, `resyn = FALSE`.
#' @return A list: `frames` (each a list with `t`, `f0`, `winlen`, `dftlen`, `sins`, and `RCN` for least
#'   squares, `S` with `frames_keepspec`, `SNR` with `resyn`), `syn` (the resynthesis or `NULL`) and `opt`.
#' @family sinusoidal modelling
#' @export
cvp_sin_analysis <- function(wav, fs, f0s, opt = list()) {
  fn <- "sin_analysis"
  wav <- .signal(wav, fn, "wav"); fs <- .rate(fs, fn)
  o <- utils::modifyList(list(win_durf0sync = TRUE, win_durnbper = 3, win_dur = 0.03, win_fn = "blackman", win_dropoutside = TRUE,
                              fharmonic = TRUE, fquasiharm = FALSE, fadapted = FALSE, use_ls = TRUE, win_ls_marg = 0.1,
                              normstr = "sum(win)", dftlen = NULL, osf = 2, frames_keepspec = FALSE, funique = TRUE, resyn = FALSE),
                         as.list(opt))
  if (is.null(opt$normstr) && "normstr" %in% names(opt)) o["normstr"] <- list(NULL)
  f0s <- as.matrix(f0s)
  if (!is.numeric(f0s) || ncol(f0s) < 1 || nrow(f0s) < 1) .fail(fn, "f0s must be a numeric matrix with times in column 1 and f0 in column 2")
  if (o$fquasiharm) o$fharmonic <- TRUE
  if (o$use_ls) o$fharmonic <- TRUE
  if (!o$use_ls && o$fquasiharm) o$fharmonic <- TRUE
  if (ncol(f0s) > 1 && any(f0s[, 2] <= 0)) .fail(fn, "if a fundamental frequency is specified, it cannot be zero")
  if (o$fharmonic) {
    if (ncol(f0s) < 2) .fail(fn, "an input f0 curve is necessary for the harmonic model")
    o$win_durf0sync <- TRUE
  }
  if (o$fadapted) {
    if (ncol(f0s) < 2) .fail(fn, "an input f0 curve is necessary for adaptivity")
    if (!o$use_ls) .fail(fn, "adaptivity with peak picking is not possible; use the LS solution")
    if (o$fquasiharm) .fail(fn, "adaptivity + quasi-harmonicity (aQHM) not implemented")
  }
  nw <- length(wav)
  syn <- wins <- NULL
  if (o$resyn) { syn <- numeric(nw); wins <- numeric(nw) }
  T <- f0s[, 1]
  if (o$fadapted) {
    times <- (0:(nw - 1)) / fs
    f1 <- cvp_interp1_extrapbounds(cvp_interp1(f0s[, 1], f0s[, 2], times, "spline", extrap = TRUE))
    p1 <- cumsum(2 * pi * f1 / fs)
  }
  nextpow2 <- function(x) ceiling(log2(x))
  if (!o$win_durf0sync) {
    winlen <- if (ncol(f0s) > 1) .mround(o$win_durnbper * fs / exp(stats::median(log(f0s[, 2]))) / 2) * 2 + 1
              else .mround(o$win_dur * fs / 2) * 2 + 1
    win <- .winnorm(.winfn(o$win_fn, winlen, fn), o$normstr)
    dftlen <- if (!is.null(o$dftlen)) o$dftlen else 2^(nextpow2(winlen) + o$osf)
    W <- cvp_delay2spec((winlen - 1) / 2, dftlen)
  }
  frames <- vector("list", length(T))
  fr <- list()
  for (ind in seq_along(T)) {
    T[ind] <- .mround(T[ind] * fs) / fs
    fr$t <- T[ind]
    if (o$win_durf0sync) {
      f0 <- f0s[ind, 2]
      fr$f0 <- f0
      winlen <- if (o$fadapted) cvp_get_optimal_winlen(f0s, fs, ind, o) else .mround(o$win_durnbper * fs / f0 / 2) * 2 + 1
      win <- .winfn(o$win_fn, winlen, fn)
      dftlen <- if (!is.null(o$dftlen)) o$dftlen else 2^(nextpow2(winlen) + o$osf)
      W <- cvp_delay2spec((winlen - 1) / 2, dftlen)
    }
    fr$winlen <- winlen; fr$dftlen <- dftlen
    winids <- seq(-(winlen - 1) / 2, by = 1, length.out = winlen)
    idscenter <- .mround(T[ind] * fs) + 1
    ids <- idscenter + winids
    if (o$win_dropoutside) {
      if (ids[1] < 1 || ids[winlen] > nw) { T[ind] <- NA; next }
      iddx <- seq_len(winlen); idsb <- ids; wavsel <- wav[ids]
    } else {
      iddx <- which(ids >= 1 & ids <= nw); idsb <- ids[iddx]
      wavsel <- numeric(winlen); wavsel[iddx] <- wav[idsb]
    }
    if (o$use_ls) {
      if (o$fadapted) {
        m <- max(f1[idsb])
        Ho <- floor((fs / 2 - m / 2) / m)
        p1sel <- if (length(idsb) < winlen) cvp_interp1(idsb, p1[idsb], ids, "nearest", extrap = TRUE) else p1[ids]
        pm <- (p1sel - p1[idscenter]) %o% (-Ho:Ho)
        Ew <- win * (.fd_cos(pm) + 1i * .fd_sin(pm))
        R <- Conj(t(Ew)) %*% Ew
        fr$RCN <- rcond(R)
        x <- solve(R, Conj(t(Ew)) %*% (wavsel * win))
        ak <- as.vector(x)[(Ho + 1):length(x)]
        cf0 <- f1[idscenter]
        fr$sins <- rbind(cf0 * (0:Ho), .fd_abs(ak), .fd_arg(ak), 0:Ho, 0)
      } else {
        Ho <- floor((fs / 2 - f0 / 2) / f0)
        fk <- f0 * (-Ho:Ho); Nbk <- length(fk)
        pm <- winids %o% (2 * pi * fk / fs)
       E <- .fd_cos(pm) + 1i * .fd_sin(pm)
        if (o$fquasiharm) {
          E <- cbind(E, winids * E)
          Ew <- win * E
          R <- Conj(t(Ew)) %*% Ew
          fr$RCN <- rcond(R)
          x <- as.vector(solve(R, Conj(t(Ew)) %*% (wavsel * win)))
          ak <- x[(Ho + 1):Nbk]
        } else {
          Ew <- win * E
          R <- Conj(t(Ew)) %*% Ew
          fr$RCN <- rcond(R)
          ak <- as.vector(solve(R, Conj(t(Ew)) %*% (wavsel * win)))
          ak <- ak[(Ho + 1):length(ak)]
        }
        fr$sins <- rbind(fk[(Ho + 1):Nbk], .fd_abs(ak), .fd_arg(ak), 0:Ho, 0)
      }
    } else {
      if (o$win_durf0sync) win <- .winnorm(win, o$normstr)
      S <- cvp_fft(wavsel * win, dftlen) * W   # fft(wavsel .* win, dftlen): r2c
      if (o$fharmonic) {
        fr$sins <- cvp_spec_getsins_f0(S, fs, f0)
        if (!o$fquasiharm) fr$sins[1, ] <- stats::median(diff(fr$sins[1, ])) * (0:(ncol(fr$sins) - 1))
      } else {
        fr$sins <- cvp_spec_getsins(S, fs)
        if (o$funique) {   # unique(): first occurrence of each frequency, ascending
          ord <- order(fr$sins[1, ])
          fr$sins <- fr$sins[, ord[!duplicated(fr$sins[1, ord])], drop = FALSE]
        }
      }
      if (o$frames_keepspec) fr$S <- cvp_spec2hspec(S)
    }
    if (o$resyn) {
      y <- 2 * cvp_sin2sig(fr$sins, fs, winlen)$s
      fr$SNR <- 20 * log10(stats::sd(wavsel) / stats::sd(wavsel - y))
      syn[idsb] <- syn[idsb] + y[iddx] * win[iddx]
      wins[idsb] <- wins[idsb] + win[iddx]
    }
    frames[[ind]] <- fr
  }
  keep <- which(!is.na(T))
  if (!length(keep)) .fail(fn, "all windows lie outside the signal")
  frames <- frames[keep]
  if (o$resyn) { i <- wins > 0; syn[i] <- syn[i] / wins[i] }
  list(frames = frames, syn = syn, opt = o)
}

#' Overlap-add synthesis from sinusoidal frames
#'
#' Resynthesises each frame with `cvp_sin2sig`, doubles it (real signal), windows and overlap-adds,
#' then normalises by the sum of the windows.
#' @param frames List of frames from `cvp_sin_analysis` (`t`, `winlen`, `sins`).
#' @param wavlen Length of the output in samples.
#' @param fs Sampling rate in Hz.
#' @param opt List with `win_fn` (default `"hanning"`) and `syn_dc` (default `TRUE`: keep the DC component).
#' @return A list with `syn`, `fs` and `opt`.
#' @family sinusoidal modelling
#' @export
cvp_sin_synthesis_ola <- function(frames, wavlen, fs, opt = list()) {
  fn <- "sin_synthesis_ola"
  fs <- .rate(fs, fn); wavlen <- .whole(wavlen, fn, "wavlen")
  o <- utils::modifyList(list(win_fn = "hanning", syn_dc = TRUE), as.list(opt))
  if (!is.list(frames) || !all(vapply(frames, function(x) is.list(x) && !is.null(x$t) && !is.null(x$winlen) && !is.null(x$sins), TRUE)))
    .fail(fn, "frames must be a list of frames with t, winlen and sins")
  syn <- wins <- numeric(wavlen)
  for (fr in frames) {
    win <- .winfn(o$win_fn, fr$winlen, fn)
    ids <- .mround(fr$t * fs) + 1 + seq(-(fr$winlen - 1) / 2, by = 1, length.out = fr$winlen)
    if (ids[1] < 1 || ids[length(ids)] > wavlen) .fail(fn, "part of the frame is out of the signal")
    sins <- if (o$syn_dc) fr$sins else fr$sins[, -1, drop = FALSE]
    y <- 2 * cvp_sin2sig(sins, fs, fr$winlen)$s
    syn[ids] <- syn[ids] + y * win
    wins[ids] <- wins[ids] + win
  }
  i <- wins > 0
  syn[i] <- syn[i] / wins[i]
  list(syn = syn, fs = fs, opt = o)
}

#' Harmonic synthesis with interpolated amplitude and phase tracks
#'
#' Resynthesises a signal from frames of harmonic parameters: the f0 curve is spline-interpolated and
#' integrated, and for each harmonic the amplitude is interpolated linearly (log scale) and the phase
#' (relative to the integrated f0) by a complex spline. Harmonics above Nyquist are not synthesised. The
#' `usemex` option (linear interpolation) is not ported.
#'
#' Based on \insertCite{Degottex2013ahm;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param frames List of frames, each a list with `t`, `f0` and `sins` (rows frequency, amplitude, phase;
#'   DC first; `NULL` or empty for a frame without parameters).
#' @param wavlen Length of the output in samples.
#' @param fs Sampling rate in Hz.
#' @param opt List with `syn_dc` (default `TRUE`: synthesise the DC component).
#' @return A list with `syn`, `fs` and `opt`.
#' @family sinusoidal modelling
#' @export
cvp_hm_synthesis4 <- function(frames, wavlen, fs, opt = list()) {
  fn <- "hm_synthesis4"
  fs <- .rate(fs, fn); wavlen <- .whole(wavlen, fn, "wavlen")
  o <- utils::modifyList(list(syn_dc = TRUE), as.list(opt))
  if (!is.list(frames) || length(frames) < 2 || !all(vapply(frames, function(x) is.list(x) && is.numeric(x$t) && is.numeric(x$f0), TRUE)))
    .fail(fn, "frames must be a list of at least two frames with t, f0 and sins")
  if (wavlen < 2) .fail(fn, "wavlen must be at least 2")
  nt <- length(frames)
  T <- vapply(frames, function(x) as.double(x$t), 0)
  f0 <- vapply(frames, function(x) as.double(x$f0), 0)
  aks <- lapply(frames, function(x) if (length(x$sins)) x$sins[2, ] * exp(1i * x$sins[3, ]) else complex(0))
  defamp <- log(10^(-300 / 20))
  times <- (0:(wavlen - 1)) / fs
  f1 <- cvp_interp1_extrapbounds(cvp_interp1(T, f0, times, "spline", extrap = TRUE))
  p1 <- cumsum(2 * pi * f1 / fs)
  p1at <- cvp_interp1_extrapbounds(cvp_interp1(times, p1, T, "linear"))
  Hmax <- max(vapply(aks, length, 0) - 1, 0)
  syn <- numeric(wavlen)
  Text <- c(times[1] - (T[2] - T[1]), T, times[wavlen] + (T[nt] - T[nt - 1]))
  track <- function(aa, def) { am <- cvp_interp1q(Text, c(def, aa, def), times); am[is.na(am)] <- def; am }
  if (o$syn_dc) {
    if (any(vapply(aks, length, 0) < 1)) .fail(fn, "every frame needs a DC component when syn_dc is TRUE")
    syn <- syn + track(vapply(aks, function(a) Re(a[1]), 0), 0)
  }
  for (h in seq_len(Hmax)) {
    has <- vapply(aks, length, 0) - 1 >= h
    phi <- ifelse(has, vapply(aks, function(a) if (length(a) > h) Arg(a[1 + h]) else 0, 0), 0)
    rp <- phi - h * p1at
    ph <- Arg(cvp_interp1(T, exp(1i * rp), times, "spline", extrap = TRUE)) + h * p1
    aa <- ifelse(has, vapply(aks, function(a) if (length(a) > h) log(Mod(a[1 + h])) else defamp, 0), defamp)
    am <- exp(track(aa, defamp))
    idx <- which(f1 * h < fs / 2)
    syn[idx] <- syn[idx] + 2 * am[idx] * cos(ph[idx])
  }
  list(syn = syn, fs = fs, opt = o)
}

# MATLAB's min/max of two numbers ignore NaN
.nmin <- function(a, b) if (is.na(a)) b else if (is.na(b)) a else min(a, b)
.nmax <- function(a, b) if (is.na(a)) b else if (is.na(b)) a else max(a, b)

#' Adaptive harmonic model analysis with iterative refinement of f0 (aHM-AIR)
#'
#' Refines an f0 curve by repeated least-squares fits of an adaptive quasi-harmonic model, increasing the
#' number of harmonics as the f0 error shrinks, then (by default) runs a final adaptive harmonic analysis
#' (`cvp_sin_analysis`). Debug output, the progress bar and `fmapin`/`fmapout` are not ported.
#'
#' Based on \insertCite{Degottex2013ahm,Degottex2012fullband;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param wav Signal (vector).
#' @param fs Sampling rate in Hz.
#' @param f0sin Matrix with times in column 1 and f0 in column 2 (positive everywhere).
#' @param opt List overriding the defaults `win_durnbper = 3`, `win_ls_marg = 0.1`, `win_fn = "blackman"`
#'   (or a function of the length), `use_f0time = FALSE`, `nbat = 1`, `maxit = 24`, `Kimin = 4`, `Kimax = 12`,
#'   `f0min = 50`, `f0max = 2000`, `df0 = 20`, `f0_prec = 0.1`, `snr_prec = 0.1` and `do_final_ahm_step = TRUE`.
#' @return A list with the refined f0 curve `f0sout` (times and f0), `frames` and `opt`. Without the final step
#'   each frame holds `t`, `winlen`, `Hmax`, `H`, `RCN`, `f0` and `sin` (rows frequency, amplitude, phase,
#'   harmonic number).
#' @family sinusoidal modelling
#' @export
cvp_ahm_air_analysis2 <- function(wav, fs, f0sin, opt = list()) {
  fn <- "ahm_air_analysis2"
  wav <- .signal(wav, fn, "wav"); fs <- .rate(fs, fn)
  o <- utils::modifyList(list(win_durnbper = 3, win_ls_marg = 0.1, win_fn = "blackman", use_f0time = FALSE, nbat = 1, maxit = 24,
                              Kimin = 4, Kimax = 12, f0min = 50, f0max = 2000, df0 = 20, f0_prec = 0.1, snr_prec = 0.1,
                              do_final_ahm_step = TRUE, use_ls = TRUE, fquasiharm = TRUE), as.list(opt))
  f0sin <- as.matrix(f0sin)
  if (!is.numeric(f0sin) || ncol(f0sin) < 2 || nrow(f0sin) < 2) .fail(fn, "f0sin must be a numeric matrix with times and f0 and at least two rows")
  if (any(f0sin[, 2] <= 0)) .fail(fn, "the fundamental frequency cannot be zero; a value is needed at all time instants")
  f0sin <- f0sin[, 1:2, drop = FALSE]
  o$f0max <- min(o$f0max, fs / 2)
  f0sin[, 2] <- pmin(o$f0max, pmax(o$f0min, f0sin[, 2]))
  maxwl <- ceiling(o$win_durnbper * fs / min(f0sin[, 2]))
  wls <- .colon(7, (sqrt(maxwl) - 3) / 100, sqrt(maxwl))
  if (length(wls) < 2) .fail(fn, "the window lengths for the main-lobe table could not be built (f0 too high for fs?)")
  wls <- .mround(wls^2)
  Bws <- vapply(wls, function(w) cvp_mainlobebw(.winfn(o$win_fn, w, fn)^2, fs), 0)
  bwof <- function(winlen) cvp_interp1(wls, Bws, winlen, "linear")
  tmargin <- 0.51 * o$win_durnbper * 1 / o$f0min
  T <- as.vector(cvp_gen_analysis_times(wav, fs, tmargin, TRUE, if (o$use_f0time) 1 else 2, f0sin, o$nbat))
  nt <- length(T)
  if (nt < 2) .fail(fn, "fewer than two analysis instants fit in the signal")
  f0s <- cvp_interp1td(f0sin, T)[, 2]
  times <- (0:(length(wav) - 1)) / fs
  winopt <- list(win_durnbper = o$win_durnbper, use_ls = TRUE, fquasiharm = TRUE, win_ls_marg = o$win_ls_marg)
  optwin <- function(ind) cvp_get_optimal_winlen(cbind(T, f0s), fs, ind, winopt)
  winlen <- Hmax <- H <- numeric(nt)
  RCN <- rep(1, nt)
  for (ind in seq_len(nt)) {
    winlen[ind] <- optwin(ind)
    Hmax[ind] <- floor((0.5 * fs - 0.5 * f0s[ind]) / f0s[ind])
    Bw <- .nmin(bwof(winlen[ind]) / 3, 0.5 * f0s[ind])
    h <- min(o$Kimax, floor(Bw / o$df0))
    H[ind] <- min(max(o$Kimin, h), Hmax[ind])
  }
  aks <- vector("list", nt); aks_new <- aks
  df0s <- rep(Inf, nt); f0s_new <- f0s
  SNRs <- matrix(0, nt, o$maxit + 2)
  toups <- seq_len(nt)
  U <- diag(nt)
  adapt <- 1
  while (length(toups) > 0 && adapt <= o$maxit) {
    f1 <- cvp_interp1_extrapbounds(cvp_interp1(T, f0s, times, "linear"))
    p1 <- cumsum(2 * pi * f1 / fs)
    for (ind in toups) {
      winlen[ind] <- optwin(ind)
      win <- .winfn(o$win_fn, winlen[ind], fn)
      winids <- seq(-(winlen[ind] - 1) / 2, by = 1, length.out = winlen[ind])
      ids <- .mround(T[ind] * fs) + 1 + winids
      if (ids[1] < 1 || ids[winlen[ind]] > length(wav)) .fail(fn, "window out of signal")
      s <- wav[ids]
      na <- length(aks[[ind]])
      if (na > 1 + Hmax[ind]) aks[[ind]] <- aks[[ind]][seq_len(1 + Hmax[ind])]
      else if (na < 1 + Hmax[ind]) aks[[ind]] <- c(aks[[ind]], numeric(1 + Hmax[ind] - na))
      half <- T >= T[ind] - (winlen[ind] - 1) / (fs * 2) & T <= T[ind] + (winlen[ind] - 1) / (fs * 2)
      is <- which(half)
      is <- c(is[1] - 1, is, is[length(is)] + 1)
      is <- is[is >= 1 & is <= nt]
      U[ind, ] <- 0; U[ind, is] <- 1
      m <- max(f1[ids])
      Ho <- floor((fs / 2 - m / 2) / m)
      pm <- (p1[ids] - p1[ids[(winlen[ind] - 1) / 2 + 1]]) %o% (-Ho:Ho)
      Nbk <- ncol(pm)
      E <- .fd_cos(pm) + 1i * .fd_sin(pm)
      E <- cbind(E, winids * E)
      Ew <- win * E
      R <- Conj(t(Ew)) %*% Ew
      RCN[ind] <- rcond(R)
      x <- as.vector(solve(R, Conj(t(Ew)) %*% (win * s)))
      ak <- x[(Ho + 1):Nbk]
      bk <- x[(length(x) - Ho):length(x)]
      aks_new[[ind]] <- ak
      y <- 2 * Re(as.vector(E[, (Ho + 1):Nbk, drop = FALSE] %*% ak))
      SNRs[ind, adapt] <- 20 * log10(stats::sd(s) / stats::sd(s - y))
      df <- fs / (2 * pi) * ((Im(bk) * Re(ak) - Im(ak) * Re(bk)) / .fd_abs(ak)^2)
      Ks <- 0:(length(ak) - 1)
      ok <- function(v) !is.na(v) & v
      iscons <- rep(TRUE, length(df)); iscons[1] <- FALSE
      iscons <- iscons & !is.na(df) & is.finite(df)
      cut <- min(Ho, H[ind]) + 2
      if (cut <= length(df)) iscons[cut:length(df)] <- FALSE
      iscons <- ok(iscons & (abs(df) < f0s[ind] / 2))
      Bw <- bwof(winlen[ind])
      iscons <- ok(iscons & (abs(df) < Bw / 3))
      iscons <- ok(iscons & (Ks * f0s[ind] + df > o$f0min))
      idx <- which(iscons)
      df0s[ind] <- if (!length(idx)) 0 else stats::median(df[idx] / Ks[idx])
      f0s_new[ind] <- max(o$f0min, min(o$f0max, f0s[ind] + df0s[ind]))
      if (H[ind] < Hmax[ind]) {
        Hmax[ind] <- floor((0.5 * fs - 0.5 * f0s_new[ind]) / f0s_new[ind])
        if (adapt == o$maxit - 1) H[ind] <- Hmax[ind]
        else {
          Bw <- .nmin(bwof(winlen[ind]) / 3, 0.5 * f0s_new[ind])
          Hnew <- floor(Bw / abs(df0s[ind]))
          H[ind] <- min(max(max(H[ind], Hnew), o$Kimin), Hmax[ind])
        }
      }
    }
    f0s <- f0s_new
    aks <- aks_new
    isfinished <- H >= Hmax
    hasconverged <- abs(df0s) * Hmax < o$f0_prec * f0s
    dSNR <- if (adapt == 1) SNRs[, adapt] else SNRs[, adapt] - SNRs[, adapt - 1]
    isimproving <- dSNR > o$snr_prec
    isdiverging <- dSNR < -o$snr_prec
    adapt <- adapt + 1
    SNRs[, adapt] <- SNRs[, adapt - 1]
    haschanged <- which(isimproving | isdiverging)
    touched <- if (length(haschanged)) rowSums(U[, haschanged, drop = FALSE]) > 0 else rep(FALSE, nt)
    toups <- which(!isfinished | touched | !hasconverged)
  }
  f0sout <- cbind(T, f0s)
  for (n in seq_len(nt)) {
    a <- aks[[n]]
    while (length(a) > 1 && a[length(a)] == 0) a <- a[-length(a)]
    aks[[n]] <- a
  }
  if (o$do_final_ahm_step) {
    fo <- list(win_durnbper = o$win_durnbper, win_ls_marg = o$win_ls_marg, win_fn = o$win_fn, fadapted = TRUE, use_ls = TRUE)
    frames <- cvp_sin_analysis(wav, fs, f0sout, fo)$frames
  } else {
    frames <- lapply(seq_len(nt), function(i) {
      Ks <- 0:(length(aks[[i]]) - 1)
      list(t = T[i], winlen = winlen[i], Hmax = Hmax[i], H = H[i], RCN = RCN[i], f0 = f0s[i],
           sin = rbind(f0s[i] * Ks, Mod(aks[[i]]), Arg(aks[[i]]), Ks))
    })
  }
  list(f0sout = f0sout, frames = frames, opt = o)
}
