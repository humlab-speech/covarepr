#' Linear prediction residual
#'
#' Removes the vocal tract resonances from speech by linear prediction in short
#' overlapping windows, leaving an estimate of the excitation signal.
#'
#' @param x Speech signal, a numeric vector.
#' @param L Window length in samples, for example `0.025 * fs` (25 ms).
#' @param shift Window shift in samples, for example `0.005 * fs` (5 ms).
#' @param order Order of the linear prediction, for example `fs / 1000 + 2`.
#'   `L`, `shift` and `order` are rounded to whole samples.
#'
#' @return A list with
#' \item{res}{the residual, as long as `x`, scaled so that its largest absolute
#'   value is 1.}
#' \item{LPCcoeff}{a matrix of predictor coefficients with `order + 1` rows and
#'   `round(length(x) / shift)` columns, one per window. Columns after the last
#'   complete window are zero.}
#'
#' @seealso [cvp_maxlpresidual()]
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' r <- cvp_lpcresidual(speech, 0.025 * fs, 0.005 * fs, fs / 1000 + 2)
#' plot(r$res[1:800], type = "l")
#' @family linear prediction residuals
#' @export
cvp_lpcresidual <- function(x, L, shift, order) {
  fn <- "lpcresidual"
  cvp_lpcresidual_raw(.signal(x, fn, "x"), .number(L, fn, "L"), .number(shift, fn, "shift"),
                      .number(order, fn, "order"))
}

#' Maximum-phase linear prediction residual
#'
#' A residual that allows for the maximum-phase part of the glottal source. It is
#' usually sparser, with clearer excitation peaks, than the conventional
#' residual of [cvp_lpcresidual()]. Windows are 25 ms long and 10 ms apart.
#'
#' Based on \insertCite{Drugman2014maxlp;textual}{covarepr}.
#'
#' @param s Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#' @param order Total prediction order, for example `fs / 1000 + 2`.
#'
#' @return The residual, a numeric vector as long as `s`, scaled so that its
#'   largest absolute value is 1.
#'
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' res <- cvp_maxlpresidual(speech, fs, fs / 1000 + 2)
#' plot(res[1:800], type = "l")
#' @references
#'   \insertAllCited{}
#' @family linear prediction residuals
#' @export
cvp_maxlpresidual <- function(s, fs, order) {
  fn <- "maxlpresidual"
  cvp_maxlpresidual_raw(.signal(s, fn, "s"), .rate(fs, fn), .number(order, fn, "order"))
}
