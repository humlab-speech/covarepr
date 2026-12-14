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
