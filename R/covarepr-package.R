#' covarepr: voice source analysis of speech
#'
#' Pitch, voicing, glottal closure instants and glottal flow from speech
#' recordings, using the algorithms of the COVAREP voice analysis repository.
#'
#' A typical analysis of one recording runs in this order:
#'
#' 1. [cvp_polarity_reskew()] finds whether the recording is inverted.
#' 2. [cvp_pitch_srh()] estimates F0 and voicing.
#' 3. [cvp_gci_sedreams()] locates the glottal closure instants.
#' 4. [cvp_iaif_gci()] or [cvp_iaif_ola()] estimates the glottal flow.
#'
#' [cvp_iaif()] inverse filters a single frame, and [cvp_lpcresidual()] and
#' [cvp_maxlpresidual()] give linear prediction residuals.
#'
#' Reference implementation: \insertCite{Degottex2014;textual}{covarepr}.
#'
#' Signals are numeric vectors holding one channel; `fs` is the sampling rate in
#' Hz. Rates of 8, 11.025, 16, 22.05, 32, 44.1, 48, 50 and 96 kHz follow COVAREP
#' most closely.
#'
#' Option `covarepr.threads` (default 2) sets the number of OpenMP threads for
#' the wavelet filtering in [cvp_peakslope()] and [cvp_mdq()] and the iteration of
#' [cvp_env_te()], and the mel cepstra of [cvp_mcep_te()] and HMPD. Results are the
#' same for any number of threads; builds without OpenMP use one.
#'
#' @references
#'   \insertAllCited{}
#'
#' @importFrom Rdpack reprompt
#' @useDynLib covarepr, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"
