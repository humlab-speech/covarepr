#' Peak slope
#'
#' Spectral slope of the maxima of an octave-band wavelet decomposition of speech,
#' per 10 ms frame (40 ms windows). Steeper (more negative) slopes go with breathier,
#' laxer phonation.
#'
#' Based on \insertCite{Kane2011,Kane2013wavelet;textual}{covarepr}.
#'
#' @param s Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#'
#' @return A matrix with one row per frame and two columns: frame centre time (s)
#'   and slope. Frames where the slope cannot be computed (silence) get 0.
#'
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' ps <- cvp_peakslope(speech, fs)
#' @references
#'   \insertAllCited{}
#' @family voice quality
#' @export
cvp_peakslope <- function(s, fs) {
  fn <- "peakslope"
  r <- cvp_peakslope_raw(.signal(s, fn, "s"), .rate(fs, fn), .threads())
  colnames(r) <- c("time", "slope")
  r
}

#' Maxima dispersion quotient
#'
#' Dispersion of the wavelet maxima around the glottal closure instants of a
#' linear prediction residual, relative to the pitch period. Higher values go
#' with breathier phonation.
#'
#' Based on \insertCite{Kane2013wavelet;textual}{covarepr}.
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
#' @references
#'   \insertAllCited{}
#' @family voice quality
#' @export
cvp_mdq <- function(res, fs, GCI) {
  fn <- "mdq"
  r <- cvp_mdq_raw(.signal(res, fn, "res"), .rate(fs, fn), .signal(GCI, fn, "GCI"), .threads())
  colnames(r) <- c("time", "mdq")
  r
}

#' Cepstral peak prominence
#'
#' Prominence of the cepstral peak in the F0 range 50-500 Hz, a measure of
#' voicing strength and breathiness, in 40 ms frames.
#'
#' Based on \insertCite{Hillenbrand1994;textual}{covarepr}.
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
#' @references
#'   \insertAllCited{}
#' @family voice quality
#' @export
cvp_cpp <- function(x, fs, smoothOpt = FALSE, normOpt = c("mean", "line", "nonorm")) {
  fn <- "cpp"
  r <- cvp_cpp_raw(.signal(x, fn, "x"), .rate(fs, fn), .flag(smoothOpt, fn, "smoothOpt"),
                   match.arg(normOpt))
  colnames(r) <- c("CPP", "sample")
  r
}

#' Voice quality parameters from the glottal flow
#'
#' Normalised amplitude quotient (NAQ), quasi-open quotient (QOQ), the level
#' difference between the first two harmonics (H1H2), the harmonic richness
#' factor (HRF) and the parabolic spectral parameter (PSP), one value per glottal
#' closure instant.
#'
#' Based on \insertCite{Alku2002,Alku1997,Hacki1989;textual}{covarepr}.
#'
#' @param gf Glottal flow, e.g. `g` from [cvp_iaif_gci()].
#' @param gfd Glottal flow derivative (`gd` from [cvp_iaif_gci()]), as long as `gf`.
#' @param fs Sampling rate in Hz; it must be a whole number.
#' @param GCI Glottal closure instants in seconds (see [cvp_gci_sedreams()]); at
#'   least two.
#'
#' @return A list `NAQ`, `QOQ`, `H1H2`, `HRF`, `PSP`; each a matrix with one row
#'   per instant and two columns: the time and the value. As in COVAREP, the time
#'   is the 1-based sample number divided by `fs`, one sample later than the
#'   instant given. Instants whose period lies outside 20-500 Hz give 0, and PSP
#'   of the first instant is 0.
#'
#' @references
#'   \insertAllCited{}
#' @family voice quality
#' @export
cvp_get_vq_params <- function(gf, gfd, fs, GCI) {
  fn <- "get_vq_params"
  gf <- .signal(gf, fn, "gf"); gfd <- .signal(gfd, fn, "gfd")
  r <- cvp_get_vq_params_raw(gf, gfd, .rate(fs, fn), .signal(GCI, fn, "GCI"))
  lapply(r, function(m) { colnames(m) <- c("time", "value"); m })
}

#' Glottal closure instants by SE-VQ
#'
#' Locates glottal closure instants by dynamic programming over peaks of the
#' linear prediction residual inside intervals set by a mean-based signal. Designed
#' for a roughly constant F0; creaky voice can be handled with a post-processing
#' step. (COVAREP's variable-F0 version `se_vq_varf0` calls a function that is not
#' part of COVAREP and cannot run, so it is not included.)
#'
#' Based on \insertCite{Kane2013gci;textual}{covarepr}.
#'
#' @param x Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#' @param F0mean Mean F0 of the voiced speech in Hz, for example from [cvp_pitch_srh()].
#' @param creak Optional: a vector as long as `x` that is 1 where creaky voice was
#'   detected, to clean up closure instants in those regions.
#'
#' @return Closure instants in seconds. Warns when no MATLAB-tabulated filter
#'   exists for `fs` (see [covarepr]).
#' @seealso [cvp_gci_sedreams()]
#' @references
#'   \insertAllCited{}
#' @family voice quality
#' @export
cvp_se_vq <- function(x, fs, F0mean, creak = NULL) {
  fn <- "se_vq"
  x <- .signal(x, fn, "x")
  creak <- if (is.null(creak)) numeric(0) else .signal(creak, fn, "creak")
  r <- cvp_se_vq_raw(x, .rate(fs, fn), .number(F0mean, fn, "F0mean"), creak)
  .parity_warning(r, fn, fs)$GCI
}

#' Creaky voice detection
#'
#' Detects creaky voice (vocal fry) with the neural network of Drugman, Kane and
#' Gobl, from 12 acoustic features (and their first and second differences) every
#' 10 ms: harmonic and residual-peak measures, zero-crossing rate, energy, F0, and
#' the power-peak, intra-frame periodicity and inter-pulse similarity criteria of
#' Ishi et al.
#'
#' Based on \insertCite{Drugman2014creak;textual}{covarepr}.
#'
#' @param x Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#'
#' @return A list with two matrices of one row per 10 ms frame: `creak_pp`, the
#'   network output (creak probability) and its sample number, and `creak_bin`,
#'   the decision (probability above 0.3 after 3-point median filtering) and its
#'   sample number.
#'
#' @section Differences from MATLAB:
#' The Ishi band-pass is unstable above 22.05 kHz in MATLAB itself and gives
#' unreliable features there. MATLAB's `filtfilt` changes algorithm at 10000
#' samples, so results for longer signals follow COVAREP only approximately
#' (see `QUIRKS.md`).
#'
#' @references
#'   \insertAllCited{}
#' @family voice quality
#' @export
cvp_detect_creaky_voice <- function(x, fs) {
  fn <- "detect_creaky_voice"
  n <- cvp_net("creak")
  r <- cvp_detect_creaky_voice_raw(.signal(x, fn, "x"), .rate(fs, fn), n$IW, n$LW, n$b1, n$b2, n$minis, n$maxis)
  r <- .parity_warning(r, fn, fs)
  list(creak_pp = cbind(r$pp, r$sample), creak_bin = cbind(r$bin, r$sample))
}
