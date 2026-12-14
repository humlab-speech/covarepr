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
