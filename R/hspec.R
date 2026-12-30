#' Full spectra from half spectra
#'
#' COVAREP's `hspec2spec`: appends the conjugated mirror image to half spectra, giving full (Hermitian)
#' spectra.
#'
#' @param hS Half spectra, one per row (a vector is one spectrum), complex.
#' @param has_nyquist `TRUE` (default) if the last bin is the Nyquist bin (even full length `2 * (n - 1)`),
#'   `FALSE` for an odd full length `2 * n - 1`.
#' @return A complex matrix, one full spectrum per row.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_hspec2spec <- function(hS, has_nyquist = TRUE) {
  fn <- "hspec2spec"
  if (!is.complex(hS) || length(dim(hS)) > 2) .fail(fn, "hS must be a complex vector or matrix")
  has_nyquist <- .flag(has_nyquist, fn, "has_nyquist")
  hS <- if (is.null(dim(hS))) matrix(hS, 1) else hS
  if (nrow(hS) < 1 || ncol(hS) < 2) .fail(fn, "hS needs at least one row and two columns")
  matrix(cvp_hspec2spec_raw(hS, has_nyquist), nrow(hS))
}

#' Frequency-warped (mel) cepstrum of half spectra
#'
#' COVAREP's `hspec2fwcep` with the default mel warping: the magnitude of each half spectrum is
#' interpolated onto the mel grid, and the real cepstrum of its logarithm is returned
#' (the first coefficient as is, the others doubled).
#'
#' @param C Half spectra, complex, one per column (a vector is one spectrum); `dftlen = 2 * (nrow(C) - 1)`.
#' @param fs Sampling rate in Hz.
#' @param order Cepstral order, a whole number from 0 to `dftlen - 1`.
#' @return A real matrix of `order + 1` rows, one cepstrum per column.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_hspec2fwcep <- function(C, fs, order) {
  fn <- "hspec2fwcep"
  if (!is.complex(C) || length(dim(C)) > 2) .fail(fn, "C must be a complex vector or matrix")
  fs <- .rate(fs, fn); order <- .whole(order, fn, "order")
  C <- if (is.null(dim(C))) matrix(C, ncol = 1) else C
  if (nrow(C) < 3 || ncol(C) < 1) .fail(fn, "C needs at least three rows and one column")
  if (order < 0 || order > 2 * (nrow(C) - 1) - 1) .fail(fn, "order must be from 0 to dftlen - 1")
  matrix(cvp_hspec2fwcep_raw(C, fs, order, .threads()), order + 1)
}

#' Half spectrum from a frequency-warped (mel) cepstrum
#'
#' COVAREP's `fwcep2hspec` with the default mel warping: the inverse of [cvp_hspec2fwcep()] up to the
#' magnitude (the phase is not kept).
#'
#' @param fwcep Cepstral coefficients (numeric vector).
#' @param fs Sampling rate in Hz.
#' @param dftlen Length of the full spectrum (even whole number).
#' @return Numeric vector of the `dftlen / 2 + 1` magnitudes of the half spectrum.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_fwcep2hspec <- function(fwcep, fs, dftlen) {
  fn <- "fwcep2hspec"
  if (!is.numeric(fwcep) || !length(fwcep) || anyNA(fwcep) || sum(dim(fwcep) > 1) > 1) .fail(fn, "fwcep must be a numeric vector")
  fs <- .rate(fs, fn); dftlen <- .whole(dftlen, fn, "dftlen")
  if (dftlen < 2 || dftlen %% 2) .fail(fn, "dftlen must be an even whole number of at least 2")
  as.vector(cvp_fwcep2hspec_raw(as.double(fwcep), fs, dftlen))
}
