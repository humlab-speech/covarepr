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

#' Vowel space area ratio
#'
#' Clusters the first two formants of a speaker with k-means started at
#' reference vowels and returns the area spanned by the clusters nearest to the
#' corner vowels, relative to the area of the reference vowels.
#'
#' @param formant_data Matrix with one row per observation and the formants in the
#'   columns, at least two, e.g. `formantPeaks` from [cvp_formant_cgdzp()].
#' @param gender `1` male (default), `0` female, `2` child.
#' @param mode `"triangle"` (default) or `"polygon"`.
#' @param scaling Bark-scale the formants before clustering.
#' @return A list: `ratio` and the 12 `centroids`. Fewer than 1000 observations
#'   inside the plausible range give a warning, `ratio = 0` and no centroids.
#' @references Sandoval, S., Berisha, V., Utianski, R. L., Liss, J. M. and Spanias,
#'   A. (2013). Automatic assessment of vowel space area. *J. Acoust. Soc. Am.*
#'   134(5), EL477-EL483.
#' @export
cvp_get_vowel_space <- function(formant_data, gender = 1, mode = "triangle", scaling = FALSE) {
  fn <- "getVowelSpace"
  if (!is.matrix(formant_data) || !is.numeric(formant_data)) .fail(fn, "formant_data must be a numeric matrix")
  if (missing(gender) && missing(mode) && missing(scaling))
    warning(fn, ": no gender specified. assumes male gender.", call. = FALSE)
  if (!isTRUE(gender %in% c(0, 1, 2)))
    .fail(fn, "wrong use of gender variable; permitted values: 1 .. male; 0 .. female; 2 .. child")
  # MATLAB checks the mode only when scaling is not given
  if (missing(scaling) && !isTRUE(mode %in% c("triangle", "polygon")))
    .fail(fn, "mode must be \"triangle\" or \"polygon\"")
  r <- cvp_get_vowel_space_raw(formant_data, gender, identical(mode, "polygon"), .flag(scaling, fn, "scaling"))
  if (r$too_few) warning(fn, ": More formant observations are required for this method to work robustly.", call. = FALSE)
  r$too_few <- NULL
  r
}

#' Glottal source by complex cepstrum decomposition
#'
#' Estimates the glottal flow derivative by isolating the maximum-phase
#' (anti-causal) component of each voiced glottal cycle, in a window centred on
#' the closure instant.
#'
#' @param wave Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#' @param gci Glottal closure instants in seconds, e.g. from [cvp_gci_sedreams()].
#' @param f0,vuv F0 in Hz and voicing decision (0/1) every 10 ms, e.g. from
#'   [cvp_pitch_srh()].
#' @return A numeric vector the length of `wave`. Warns when no tabulated low-pass
#'   design exists for `fs`.
#' @references Drugman, T., Bozkurt, B. and Dutoit, T. (2011). Causal-anticausal
#'   decomposition of speech using complex cepstrum for glottal source estimation.
#'   *Speech Communication*, 53(6), 855-866.
#' @export
cvp_complex_cepstrum <- function(wave, fs, gci, f0, vuv) {
  fn <- "complex_cepstrum"
  r <- cvp_complex_cepstrum_raw(.signal(wave, fn, "wave"), .rate(fs, fn), .signal(gci, fn, "gci"),
                                .signal(f0, fn, "f0"), .signal(vuv, fn, "vuv"))
  .parity_warning(r, fn, fs)$GlottalSource
}

#' Modified group delay features
#'
#' Modified group delay spectrogram and cepstral features of 25 ms frames, after
#' pre-emphasis, as used for detecting synthetic and converted speech. Unlike the
#' MATLAB original this takes a signal, not a file name.
#'
#' @param speech Speech signal, a numeric vector.
#' @param fs Sampling rate in Hz.
#' @param rho,gamma Shape parameters of the modified group delay spectrum.
#' @param num_coeff Number of cepstral coefficients (at most 256).
#' @param frame_shift Frame shift in seconds.
#' @return A list: `grp_phase`, the 257-bin modified group delay spectrogram with
#'   one column per frame; `cep`, one row per frame and `num_coeff` columns; and
#'   `ts`, the frame centres in seconds.
#' @references Wu, Z., Chng, E. S. and Li, H. (2012). Detecting converted speech
#'   and natural speech for anti-spoofing attack in speaker recognition.
#'   *Proc. Interspeech*.
#' @export
cvp_modified_group_delay_feature <- function(speech, fs, rho = 0.4, gamma = 0.9, num_coeff = 12, frame_shift = 0.010) {
  fn <- "modified_group_delay_feature"
  cvp_modified_group_delay_raw(.signal(speech, fn, "speech"), .rate(fs, fn), .number(rho, fn, "rho"), .number(gamma, fn, "gamma"),
                               .number(num_coeff, fn, "num_coeff"), .number(frame_shift, fn, "frame_shift"))
}

#' Maximum voiced frequency
#'
#' Estimates, at each analysis instant, the frequency above which the speech is
#' noise-like, from the amplitude spectrum, the phase coherence between harmonics
#' and between glottal cycles. Five variants are returned.
#'
#' @param wave Speech signal, a numeric vector.
#' @param Fs Sampling rate in Hz, a whole number.
#' @param f0 F0 in Hz at each analysis instant, `0` where unvoiced, e.g. F0 times
#'   voicing from [cvp_pitch_srh()].
#' @param t Analysis instants in seconds.
#' @return A list of five vectors in Hz, one value per instant: `AS_IHPC`,
#'   `AS_IHPC_ICPC` (the two recommended), `AS`, `IHPC` and `ICPC`. An F0 below
#'   11 Hz, or one so high that no harmonic fits below `Fs / 2`, is an error, as
#'   in MATLAB.
#' @references Drugman, T. and Stylianou, Y. (2014). Maximum voiced frequency
#'   estimation: exploiting amplitude and phase spectra. *IEEE Signal Processing
#'   Letters*, 21(10), 1230-1234.
#' @export
cvp_maximum_voiced_frequency <- function(wave, Fs, f0, t) {
  fn <- "maximum_voiced_frequency"
  cvp_maximum_voiced_frequency_raw(.signal(wave, fn, "wave"), .rate(Fs, fn), .signal(f0, fn, "f0"), .signal(t, fn, "t"))
}
