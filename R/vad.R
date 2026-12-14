#' Voice activity features: summed residual harmonics
#'
#' Frame-wise (10 ms, 100 ms windows) strength of the harmonic peaks of a linear
#' prediction residual, using the summation of residual harmonics criterion. The
#' residual is resampled to 16 kHz when `fs` is higher.
#'
#' @param res Linear prediction residual, e.g. from [cvp_lpcresidual()].
#' @param fs Sampling rate in Hz.
#' @param F0min,F0max F0 search range in Hz.
#'
#' @return A list: `SRHVal1`, the harmonic strength of the length-normalised
#'   spectrum, and `SRHVal2`, of the unnormalised one. Each has one value per frame
#'   with five zeros at both ends.
#' @references Drugman, T. and Alwan, A. (2011). Joint robust voicing detection and
#'   pitch estimation based on residual harmonics. *Proc. Interspeech*, 1973-1976.
#' @export
cvp_vad_srh <- function(res, fs, F0min, F0max) {
  fn <- "VAD_SRH"
  cvp_vad_srh_raw(.signal(res, fn, "res"), .rate(fs, fn), .number(F0min, fn, "F0min"), .number(F0max, fn, "F0max"))
}

#' Voice activity features: mel cepstra
#'
#' Thirteen mel-warped cepstral coefficients of 30 ms frames every 10 ms, after
#' pre-emphasis, with each coefficient's mean removed.
#'
#' @param wave Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#' @return A matrix with 13 rows and one column per frame.
#' @references Drugman, T., Stylianou, Y., Kida, Y. and Akamine, M. (2015). Voice
#'   activity detection: merging source and filter-based information. *IEEE Signal
#'   Processing Letters*, 23(2), 252-256.
#' @export
cvp_vad_mfcc <- function(wave, fs) {
  fn <- "VAD_MFCC"
  cvp_vad_mfcc_raw(.signal(wave, fn, "wave"), .rate(fs, fn))
}

#' Voice activity detection by merging source and filter information
#'
#' Combines three neural networks, on mel cepstra, on the features of Sadjadi and
#' Hansen, and on cepstral peak prominence and residual harmonics, into a speech
#' presence probability every 10 ms. The signal is resampled to 16 kHz.
#'
#' @param wave Speech signal, a numeric vector; scaled to a peak of 1 if it exceeds it.
#' @param fs Sampling rate in Hz.
#'
#' @return A list: `Outs_Final`, the probability (geometric mean of the three
#'   networks), `Outs_MFCC`, `Outs_Sadjadi` and `Outs_New`, the individual outputs,
#'   and `t`, the frame times in seconds.
#' @references Drugman, T., Stylianou, Y., Kida, Y. and Akamine, M. (2015). Voice
#'   activity detection: merging source and filter-based information. *IEEE Signal
#'   Processing Letters*, 23(2), 252-256.
#' @export
cvp_vad_drugman <- function(wave, fs) {
  fn <- "VAD_Drugman"
  cvp_vad_drugman_raw(.signal(wave, fn, "wave"), .rate(fs, fn), cvp_net("vad_mfcc"), cvp_net("vad_sadjadi"), cvp_net("vad_new"))
}
