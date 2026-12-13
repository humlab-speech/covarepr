#' Peak slope
#'
#' Spectral slope of the maxima of an octave-band wavelet decomposition of speech,
#' per 10 ms frame (40 ms windows). Steeper (more negative) slopes go with breathier,
#' laxer phonation.
#'
#' @param s Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#'
#' @return A matrix with one row per frame and two columns: frame centre time (s)
#'   and slope. Frames where the slope cannot be computed (silence) get 0.
#'
#' @references Kane, J. and Gobl, C. (2011). Identifying regions of non-modal
#'   phonation using features of the voice source. *Proc. Interspeech*;
#'   Kane, J. and Gobl, C. (2013). Wavelet maxima dispersion for breathy to tense
#'   voice discrimination. *IEEE Trans. Audio, Speech, Lang. Process.*, 21(6).
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' ps <- cvp_peakslope(speech, fs)
#' @export
cvp_peakslope <- function(s, fs) {
  fn <- "peakslope"
  r <- cvp_peakslope_raw(.signal(s, fn, "s"), .rate(fs, fn))
  colnames(r) <- c("time", "slope")
  r
}

#' Maxima dispersion quotient
#'
#' Dispersion of the wavelet maxima around the glottal closure instants of a
#' linear prediction residual, relative to the pitch period. Higher values go
#' with breathier phonation.
#'
#' @param res Linear prediction residual (see [cvp_lpcresidual()]).
#' @param fs Sampling rate in Hz.
#' @param GCI Glottal closure instants in seconds (see [cvp_gci_sedreams()]).
#'   Duplicates are removed and the instants sorted; at least two distinct
#'   instants are needed.
#'
#' @return A matrix with one row per distinct instant and two columns: time (s)
#'   and the quotient. Instants too close to the ends of `res` get 0.
#'
#' @references Kane, J. and Gobl, C. (2013). Wavelet maxima dispersion for breathy
#'   to tense voice discrimination. *IEEE Trans. Audio, Speech, Lang. Process.*,
#'   21(6), 1170-1179.
#' @export
cvp_mdq <- function(res, fs, GCI) {
  fn <- "mdq"
  r <- cvp_mdq_raw(.signal(res, fn, "res"), .rate(fs, fn), .signal(GCI, fn, "GCI"))
  colnames(r) <- c("time", "mdq")
  r
}

#' Cepstral peak prominence
#'
#' Prominence of the cepstral peak in the F0 range 50-500 Hz, a measure of
#' voicing strength and breathiness, in 40 ms frames.
#'
#' @param x Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#' @param smoothOpt Smooth the cepstrogram over time and quefrency (10 point
#'   moving averages) and use a 2 ms frame shift instead of 10 ms.
#' @param normOpt Reference level subtracted from the peak: `"mean"` (default),
#'   `"line"` (regression line, as Hillenbrand et al.) or `"nonorm"`.
#'
#' @return A matrix with one row per frame and two columns: the prominence and
#'   the sample number (1-based) of the frame centre. Note that COVAREP's own
#'   `cpp.m` first multiplies the signal by 0.03 (`[1 - 0.97]`, evidently meant
#'   as a pre-emphasis filter); this is reproduced.
#'
#' @references Hillenbrand, J., Cleveland, R. A. and Erickson, R. L. (1994).
#'   Acoustic correlates of breathy vocal quality. *J. Speech Hear. Res.*, 37,
#'   769-778.
#' @export
cvp_cpp <- function(x, fs, smoothOpt = FALSE, normOpt = c("mean", "line", "nonorm")) {
  fn <- "cpp"
  r <- cvp_cpp_raw(.signal(x, fn, "x"), .rate(fs, fn), .flag(smoothOpt, fn, "smoothOpt"),
                   match.arg(normOpt))
  colnames(r) <- c("CPP", "sample")
  r
}
