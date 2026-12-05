#' Speech polarity
#'
#' Detects whether a recording is inverted, which some microphones and recording
#' chains cause. Closure instant detection and inverse filtering assume the right
#' polarity, so multiply the signal by the result before using them. Uses the
#' RESKEW method (residual excitation skewness).
#'
#' @param s Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#' @param use_maxlpresidual Use [cvp_maxlpresidual()] instead of the
#'   conventional residual.
#'
#' @return `1` (correct) or `-1` (inverted). Signals without usable content can
#'   give `0` or `NaN`.
#'
#' @references Drugman, T. (2013). Residual excitation skewness for automatic
#'   speech polarity detection. *IEEE Signal Processing Letters*, 20(4), 387-390.
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' polarity <- cvp_polarity_reskew(speech, fs)
#' speech <- polarity * speech
#' @export
cvp_polarity_reskew <- function(s, fs, use_maxlpresidual = FALSE) {
  fn <- "polarity_reskew"
  r <- cvp_polarity_reskew_raw(.signal(s, fn, "s"), .rate(fs, fn),
                               .flag(use_maxlpresidual, fn, "use_maxlpresidual"))
  .parity_warning(r, fn, fs)$polarity
}

#' Pitch and voicing
#'
#' Estimates the fundamental frequency (F0) and a voicing decision in 100 ms
#' frames with the Summation of Residual Harmonics (SRH) method, which holds up
#' well in noise. Signals sampled above 16 kHz are resampled to 16 kHz first.
#'
#' @param wave Speech signal, a numeric vector of at least 100 ms.
#' @param fs Sampling rate in Hz, a whole number of at least 1000.
#' @param f0min,f0max Lowest and highest F0 to consider, in Hz. The range is
#'   narrowed automatically around the speaker's typical F0.
#' @param hopsize Time between frames in milliseconds.
#'
#' @return A list of vectors with one element per frame:
#' \item{F0s}{F0 in Hz, given for unvoiced frames too.}
#' \item{VUVDecisions}{1 for voiced frames, 0 for unvoiced.}
#' \item{SRHVal}{strength of the harmonic evidence behind the decision.}
#' \item{time}{frame centre in seconds.}
#'
#' @references Drugman, T. and Alwan, A. (2011). Joint robust voicing detection
#'   and pitch estimation based on residual harmonics. *Proc. Interspeech*.
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' pitch <- cvp_pitch_srh(speech, fs, f0min = 50, f0max = 500)
#' median(pitch$F0s[pitch$VUVDecisions == 1])
#' @export
cvp_pitch_srh <- function(wave, fs, f0min, f0max, hopsize = 10) {
  fn <- "pitch_srh"
  cvp_pitch_srh_raw(.signal(wave, fn, "wave"), .rate(fs, fn), .number(f0min, fn, "f0min"),
                    .number(f0max, fn, "f0max"), .number(hopsize, fn, "hopsize"))
}

#' Glottal closure instants
#'
#' Locates the instants of glottal closure with the SEDREAMS method (Speech Event
#' Detection based on the Residual Excitation And Mean-based Signal). Instants
#' are reported in unvoiced stretches too; use the voicing decision of
#' [cvp_pitch_srh()] to discard them.
#'
#' @param wave Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#' @param f0mean Typical F0 of the speaker in Hz, for example the median F0 of
#'   the voiced frames.
#' @param polarity `1` or `-1`, see [cvp_polarity_reskew()].
#' @param use_maxlpresidual Use [cvp_maxlpresidual()] instead of the
#'   conventional residual.
#'
#' @return A list with
#' \item{gci}{closure instants in seconds. The vector can end in unused entries
#'   with the value `-1 / fs`; keep the positive ones.}
#' \item{MeanBasedSignal}{the smoothed signal that delimits where each closure is
#'   searched for.}
#' \item{res}{the residual excitation signal.}
#'
#' @references Drugman, T., Thomas, M., Gudnason, J., Naylor, P. and Dutoit, T.
#'   (2012). Detection of glottal closure instants from speech signals: a
#'   quantitative review. *IEEE Transactions on Audio, Speech and Language
#'   Processing*, 20(3), 994-1006.
#' @examples
#' fs <- 16000
#' pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
#' speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
#' gci <- cvp_gci_sedreams(speech, fs, f0mean = 120, polarity = 1)$gci
#' gci <- gci[gci > 0]
#' head(diff(gci))
#' @export
cvp_gci_sedreams <- function(wave, fs, f0mean, polarity, use_maxlpresidual = FALSE) {
  fn <- "gci_sedreams"
  r <- cvp_gci_sedreams_raw(.signal(wave, fn, "wave"), .rate(fs, fn), .number(f0mean, fn, "f0mean"),
                            .number(polarity, fn, "polarity"),
                            .flag(use_maxlpresidual, fn, "use_maxlpresidual"))
  .parity_warning(r, fn, fs)[c("gci", "MeanBasedSignal", "res")]
}
