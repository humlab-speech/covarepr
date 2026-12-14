#' Formant tracking by chirp group delay
#'
#' Tracks the first five formants by picking peaks in the differential phase
#' spectrum of the chirp z-transform of the zero-phase version of each frame,
#' then removes discontinuous tracks and fills gaps from neighbouring frames.
#'
#' @param wave Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#' @param frameSize,frameShift Frame length and shift in ms.
#' @return A list: `formantPeaks`, a matrix with one row per frame and five
#'   columns of frequencies in Hz (`0`: no estimate), and `t_analysis`, the frame
#'   centres in seconds. Both are empty when the signal is shorter than one frame.
#' @references Bozkurt, B., Doval, B., D'Alessandro, C. and Dutoit, T. (2004).
#'   Improved differential phase spectrum processing for formant tracking.
#'   *Proc. ICSLP*.
#' @export
cvp_formant_cgdzp <- function(wave, fs, frameSize = 30, frameShift = 10) {
  fn <- "formant_CGDZP"
  cvp_formant_cgdzp_raw(.signal(wave, fn, "wave"), .rate(fs, fn), .number(frameSize, fn, "frameSize"),
                        .number(frameShift, fn, "frameShift"))
}
