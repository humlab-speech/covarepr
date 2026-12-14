# Glottal source models (plan M4).

#' Rd to the LF timing parameters
#'
#' Maps the voice quality parameter Rd to the relative times `te`, `tp` and `ta` of the
#' Liljencrants-Fant model (Fant 1995 regression).
#'
#' Based on \insertCite{Fant1995;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param Rd Numeric vector.
#' @return A list with `te`, `tp` and `ta`, relative to the period.
#' @family glottal flow models
#' @export
cvp_Rd2tetpta <- function(Rd) {
  if (!is.numeric(Rd) || !length(Rd)) .fail("Rd2tetpta", "Rd must be a non-empty numeric vector")
  cvp_Rd2tetpta_raw(as.double(Rd))
}

#' Spectrum of the LF glottal flow derivative
#'
#' Analytic spectrum of the Liljencrants-Fant model at the frequencies `f`
#' (Fant 1985, Doval et al. 2006). Do not include 0 Hz in `f`: the formula divides by zero there.
#'
#' Based on \insertCite{Fant1985;textual}{covarepr}.
#'
#' @references
#'   \insertAllCited{}
#' @param f Frequencies in Hz.
#' @param fs Sampling rate in Hz (scales the result).
#' @param T0 Period in seconds.
#' @param Ee Excitation strength.
#' @param te,tp,ta Relative times of the model (see `cvp_Rd2tetpta`).
#' @return A complex vector, one value per `f`.
#' @family glottal flow models
#' @export
cvp_gfm_spec_lf <- function(f, fs, T0, Ee, te, tp, ta) {
  fn <- "gfm_spec_lf"
  if (!is.numeric(f)) .fail(fn, "f must be numeric")
  cvp_gfm_spec_lf_raw(as.double(f), .rate(fs, fn), .number(T0, fn, "T0"), .number(Ee, fn, "Ee"),
                      .number(te, fn, "te"), .number(tp, fn, "tp"), .number(ta, fn, "ta"))
}
