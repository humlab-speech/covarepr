#' Glottal inverse filtering of one frame
#'
#' Estimates the glottal flow and the vocal tract filter of a short speech frame
#' by Iterative Adaptive Inverse Filtering (IAIF). For whole recordings use
#' [cvp_iaif_gci()] or [cvp_iaif_ola()].
#'
#' @param x Speech frame, a numeric vector, typically 25 to 50 ms.
#' @param fs Sampling rate in Hz, above 200.
#' @param p_vt Order of the vocal tract model; `2 * round(fs / 2000) + 4` by
#'   default.
#' @param p_gl Order of the glottal source model; `2 * round(fs / 4000)` by
#'   default.
#' @param d Coefficient of the leaky integrator, close to but below 1.
#' @param hpfilt How many times to apply the high-pass filter that removes low
#'   frequency noise; `0` for none.
#' @param hpfilter_in High-pass filter coefficients to use. By default a filter
#'   suited to `fs` is designed; pass `hpfilter_out` from an earlier call to
#'   reuse it.
#'
#' @return A list with
#' \item{g}{glottal flow.}
#' \item{dg}{derivative of the glottal flow.}
#' \item{a}{vocal tract coefficients, `p_vt + 1` values.}
#' \item{ag}{glottal source coefficients, `p_gl + 1` values.}
#' \item{hpfilter_out}{the high-pass filter used.}
#' All but `hpfilter_out` are empty if the frame is not longer than `p_vt`.
#'
#' @references Alku, P. (1992). Glottal wave analysis with pitch synchronous
#'   iterative adaptive inverse filtering. *Speech Communication*, 11(2-3),
#'   109-118. Original MATLAB implementation by Tuomo Raitio (Aalto University).
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' r <- cvp_iaif(speech[1001:1400], fs)
#' plot(r$g, type = "l", ylab = "glottal flow")
#' @export
cvp_iaif <- function(x, fs, p_vt = NULL, p_gl = NULL, d = 0.99, hpfilt = 1, hpfilter_in = numeric(0)) {
  fn <- "iaif"
  fs <- .rate(fs, fn)
  p <- .orders(fs, p_vt, p_gl, fn)
  cvp_iaif_raw(.signal(x, fn, "x"), fs, p$vt, p$gl, .number(d, fn, "d"), .whole(hpfilt, fn, "hpfilt"),
               .signal(hpfilter_in, fn, "hpfilter_in"))
}

#' Glottal inverse filtering synchronised to closure instants
#'
#' Applies [cvp_iaif()] to a window of two periods around every glottal closure
#' instant and adds the results together.
#'
#' @inheritParams cvp_iaif
#' @param x Speech signal, a numeric vector.
#' @param GCI Glottal closure instants in seconds, at least two, in increasing
#'   order; see [cvp_gci_sedreams()].
#'
#' @return A list with
#' \item{g}{glottal flow, as long as `x`.}
#' \item{gd}{derivative of the glottal flow, as long as `x`.}
#' \item{a}{vocal tract coefficients, a matrix with one column per instant.}
#' \item{ag}{glottal source coefficients, a matrix with one column per instant.}
#'
#' @references Alku, P. (1992). Glottal wave analysis with pitch synchronous
#'   iterative adaptive inverse filtering. *Speech Communication*, 11(2-3),
#'   109-118. Original MATLAB implementation by Tuomo Raitio (Aalto University),
#'   overlap and add by John Kane (Trinity College Dublin).
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' gci <- cvp_gci_sedreams(speech, fs, f0mean = 120, polarity = 1)$gci
#' flow <- cvp_iaif_gci(speech, fs, gci[gci > 0])
#' plot(flow$g[1001:1400], type = "l", ylab = "glottal flow")
#' @export
cvp_iaif_gci <- function(x, fs, GCI, p_vt = NULL, p_gl = NULL, d = 0.99, hpfilt = 1) {
  fn <- "iaif_gci"
  fs <- .rate(fs, fn)
  p <- .orders(fs, p_vt, p_gl, fn)
  cvp_iaif_gci_raw(.signal(x, fn, "x"), fs, .signal(GCI, fn, "GCI"), p$vt, p$gl, .number(d, fn, "d"),
                   .whole(hpfilt, fn, "hpfilt"))
}

#' Glottal inverse filtering in fixed frames
#'
#' Applies [cvp_iaif()] to overlapping frames of fixed length and combines them
#' by windowed overlap-add. Needs no closure instants.
#'
#' @inheritParams cvp_iaif
#' @param x Speech signal, a numeric vector.
#' @param winLen Frame length in samples; 25 ms by default.
#' @param winShift Frame shift in samples; 5 ms by default. Successive frames
#'   start `winShift - 1` samples apart, as in COVAREP.
#'
#' @return A list with
#' \item{g}{glottal flow, as long as `x`.}
#' \item{gd}{derivative of the glottal flow, as long as `x`.}
#' \item{a}{vocal tract coefficients, a matrix with one column per frame.}
#' \item{ag}{glottal source coefficients, a matrix with one column per frame.}
#'
#' @references Alku, P. (1992). Glottal wave analysis with pitch synchronous
#'   iterative adaptive inverse filtering. *Speech Communication*, 11(2-3),
#'   109-118. Original MATLAB implementation by Tuomo Raitio (Aalto University).
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' flow <- cvp_iaif_ola(speech, fs)
#' plot(flow$g[1001:1400], type = "l", ylab = "glottal flow")
#' @export
cvp_iaif_ola <- function(x, fs, winLen = NULL, winShift = NULL, p_vt = NULL, p_gl = NULL, d = 0.99,
                         hpfilt = 1) {
  fn <- "iaif_ola"
  fs <- .rate(fs, fn)
  if (is.null(winLen)) winLen <- .mround(25 / 1000 * fs)
  if (is.null(winShift)) winShift <- .mround(5 / 1000 * fs)
  p <- .orders(fs, p_vt, p_gl, fn)
  cvp_iaif_ola_raw(.signal(x, fn, "x"), fs, .whole(winLen, fn, "winLen"), .whole(winShift, fn, "winShift"),
                   p$vt, p$gl, .number(d, fn, "d"), .whole(hpfilt, fn, "hpfilt"))
}

# COVAREP's default model orders
.orders <- function(fs, p_vt, p_gl, fn) {
  if (is.null(p_vt)) p_vt <- 2 * .mround(fs / 2000) + 4
  if (is.null(p_gl)) p_gl <- 2 * .mround(fs / 4000)
  list(vt = .whole(p_vt, fn, "p_vt"), gl = .whole(p_gl, fn, "p_gl"))
}
