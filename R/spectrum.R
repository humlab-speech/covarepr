#' Fan-chirp transform
#'
#' Spectrum of a short, usually windowed, signal on a fan of chirps instead of
#' parallel sinusoids, so that harmonics of a gliding F0 stay sharp. Direct
#' evaluation, cost proportional to `N * length(x)`.
#'
#' @param x Short signal, a numeric vector.
#' @param ahat Relative F0 slope divided by the sampling rate, `a / fs`.
#' @param N Number of bins; at least `length(x)` (default `length(x)`).
#' @param ks Bin indices to compute; default all, in FFT order.
#' @return Complex vector of the transform.
#' @references Weruaga, L. and Kepesi, M. (2007). The fan-chirp transform for
#'   non-stationary harmonic signals. *Signal Processing*, 87(6), 1504-1522.
#' @export
cvp_fcht <- function(x, ahat, N = length(x), ks = numeric(0)) {
  fn <- "fcht"
  x <- .signal(x, fn, "x")
  ahat <- .number(ahat, fn, "ahat")
  if (abs(ahat) > 2 / length(x)) warning(fn, ": The focal point of the FChT is inside the window.", call. = FALSE)
  cvp_fcht_raw(x, ahat, .number(N, fn, "N"), .signal(ks, fn, "ks"))
}

#' Short-time fan-chirp transform
#'
#' Fan-chirp transform of successive windowed frames, with the chirp rate of each
#' frame taken from the slope of an F0 track.
#'
#' @param x Signal, a numeric vector.
#' @param win Window, of odd length.
#' @param noverlap Overlap of successive frames in samples.
#' @param dftlen Even number of bins, at least the window length.
#' @param fs Sampling rate in Hz.
#' @param f0s Matrix with two columns, time in s and F0 in Hz, at least two rows.
#' @return A list: `X`, the complex spectrogram (`dftlen / 2 + 1` rows, one column
#'   per frame); `F`, the bin frequencies; `T`, the window centres in s; and `as`,
#'   the relative F0 slope of each frame divided by `fs`.
#' @references Kepesi, M. and Weruaga, L. (2006). Adaptive chirp-based
#'   time-frequency analysis of speech signals. *Speech Communication*, 48(5),
#'   474-492.
#' @export
cvp_fchtgram <- function(x, win, noverlap, dftlen, fs, f0s) {
  fn <- "fchtgram"
  if (!is.matrix(f0s) || !is.numeric(f0s)) .fail(fn, "f0s must be a numeric matrix")
  r <- cvp_fchtgram_raw(.signal(x, fn, "x"), .signal(win, fn, "win"), .number(noverlap, fn, "noverlap"),
                        .number(dftlen, fn, "dftlen"), .rate(fs, fn), f0s)
  if (length(r$as) && any(abs(r$as) > 2 / length(win)))
    warning(fn, ": The focal point of the FChT is inside the window.", call. = FALSE)
  r
}

#' Spectrum from ARMA coefficients
#'
#' Half spectrum of the transfer function `g * B(z) / A(z)`.
#'
#' With vectors `b` and `a` (either may be `NULL` for 1) one spectrum is made. If
#' `b` or `a` is a matrix, each row is one frame and `g` has one value per frame.
#' A single coefficient is a pure gain.
#'
#' @param g Gain, linear.
#' @param b,a Numeric vectors, or matrices with one frame per row, of MA and AR
#'   coefficients; `NULL` or empty for none.
#' @param dftlen Length of the full spectrum.
#' @return A complex vector of `dftlen / 2 + 1` bins (`(dftlen - 1) / 2 + 1` for
#'   odd `dftlen`), or a matrix with one row per frame.
#' @export
cvp_gba2hspec <- function(g, b = NULL, a = NULL, dftlen) {
  fn <- "gba2hspec"
  dftlen <- .number(dftlen, fn, "dftlen")
  g <- .signal(g, fn, "g")
  b0 <- if (is.null(b)) numeric(0) else b
  a0 <- if (is.null(a)) numeric(0) else a
  if (!is.numeric(b0) || !is.numeric(a0)) .fail(fn, "b and a must be numeric")
  multi <- is.matrix(b0) && min(dim(b0)) > 1 || is.matrix(a0) && min(dim(a0)) > 1
  as_rows <- function(m) if (is.matrix(m)) m else matrix(as.double(m), nrow = if (length(m)) 1L else 0L)
  if (multi || length(g) > 1) {
    return(cvp_gba2hspec_frames_raw(g, as_rows(b0), as_rows(a0), dftlen))
  }
  if (length(g) != 1) .fail(fn, "g must be a single number for one frame")
  cvp_gba2hspec_frame_raw(g, if (length(b0)) as.double(b0) else 1, if (length(a0)) as.double(a0) else 1, dftlen)
}

#' Phase unwrapping by the Schur-Cohn zero count
#'
#' Exact unwrapping of the phase of the DFT of a real frame. The number of zeros
#' outside the unit circle, from the modified Schur-Cohn algorithm, fixes the
#' unwrapped phase at the Nyquist frequency; the resolution is doubled until the
#' two agree.
#'
#' The recursion draws one random number in the degenerate case of a reflection
#' coefficient of exactly magnitude one, so results there depend on the random seed.
#'
#' @param x Real signal frame, a numeric vector.
#' @param Nfft Number of phase samples (default: next power of two of
#'   `length(x)`); an odd value is raised by one with a message.
#' @return The unwrapped phase, starting at 0, `Nfft` values for bins `0 ..` just
#'   below the sampling rate.
#' @references Drugman, T. and Stylianou, Y. (2015). Fast and accurate phase
#'   unwrapping. *Proc. Interspeech*.
#' @export
cvp_drugmanunwrapping <- function(x, Nfft = NULL) {
  fn <- "drugmanunwrapping"
  r <- cvp_drugman_unwrapping_raw(.signal(x, fn, "x"), if (is.null(Nfft)) 0 else .number(Nfft, fn, "Nfft"), numeric(0))
  if (r$corrected) message(fn, ": Nfft not a multiple of 2: corrected")
  if (r$not_converged) warning(fn, ": convergence not reached after 12 iterations", call. = FALSE)
  r$ph
}
