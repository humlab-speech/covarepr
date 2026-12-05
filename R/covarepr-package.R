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
#' Signals are numeric vectors holding one channel; `fs` is the sampling rate in
#' Hz. Rates of 8, 11.025, 16, 22.05, 32, 44.1, 48 and 96 kHz follow COVAREP
#' most closely.
#'
#' @references
#' Degottex, G., Kane, J., Drugman, T., Raitio, T. and Scherer, S. (2014).
#' COVAREP - a collaborative voice analysis repository for speech technologies.
#' *Proc. ICASSP*, 960-964. \doi{10.1109/ICASSP.2014.6853739}
#'
#' @useDynLib covarepr, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"
