#' Full spectra from half spectra
#'
#' COVAREP's `hspec2spec`: appends the conjugated mirror image to half spectra, giving full (Hermitian)
#' spectra.
#'
#'
#' Based on \insertCite{Degottex2014;textual}{covarepr} (COVAREP `misc/hspec2spec.m`). Non-finite values are rejected with an error (MATLAB would propagate them).
#'
#' @references
#'   \insertAllCited{}
#' @param hS Half spectra, one per row (a vector is one spectrum), complex.
#' @param has_nyquist `TRUE` (default) if the last bin is the Nyquist bin (even full length `2 * (n - 1)`),
#'   `FALSE` for an odd full length `2 * n - 1`.
#' @return A complex matrix, one full spectrum per row.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_hspec2spec <- function(hS, has_nyquist = TRUE) {
  fn <- "hspec2spec"
  if (!is.complex(hS) || length(dim(hS)) > 2 || !all(is.finite(hS))) .fail(fn, "hS must be a finite complex vector or matrix")
  has_nyquist <- .flag(has_nyquist, fn, "has_nyquist")
  hS <- if (is.null(dim(hS))) matrix(hS, 1) else hS
  if (nrow(hS) < 1 || ncol(hS) < 2) .fail(fn, "hS needs at least one row and two columns")
  cvp_hspec2spec_raw(hS, has_nyquist)
}

#' Frequency-warped (mel) cepstrum of half spectra
#'
#' COVAREP's `hspec2fwcep` with the default mel warping: the magnitude of each half spectrum is
#' interpolated onto the mel grid, and the real cepstrum of its logarithm is returned
#' (the first coefficient as is, the others doubled).
#'
#'
#' Based on \insertCite{Degottex2014;textual}{covarepr} (COVAREP `envelope/hspec2fwcep.m`). Non-finite values are rejected with an error (MATLAB would propagate NaN).
#'
#' @references
#'   \insertAllCited{}
#' @param C Half spectra, complex, one per column (a vector is one spectrum); `dftlen = 2 * (nrow(C) - 1)`.
#' @param fs Sampling rate in Hz.
#' @param order Cepstral order, a whole number from 0 to `dftlen - 1`.
#' @return A real matrix of `order + 1` rows, one cepstrum per column.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_hspec2fwcep <- function(C, fs, order) {
  fn <- "hspec2fwcep"
  if (!is.complex(C) || length(dim(C)) > 2 || !all(is.finite(C))) .fail(fn, "C must be a finite complex vector or matrix")
  fs <- .rate(fs, fn); order <- .whole(order, fn, "order")
  C <- if (is.null(dim(C))) matrix(C, ncol = 1) else C
  if (nrow(C) < 3 || ncol(C) < 1) .fail(fn, "C needs at least three rows and one column")
  if (order < 0 || order > 2 * (nrow(C) - 1) - 1) .fail(fn, "order must be from 0 to dftlen - 1")
  cvp_hspec2fwcep_raw(C, fs, order, .threads())
}

#' Half spectrum from a frequency-warped (mel) cepstrum
#'
#' COVAREP's `fwcep2hspec` with the default mel warping: the inverse of [cvp_hspec2fwcep()] up to the
#' magnitude (the phase is not kept).
#'
#'
#' Based on \insertCite{Degottex2014;textual}{covarepr} (COVAREP `envelope/fwcep2hspec.m`). Non-finite values are rejected with an error (MATLAB would propagate them).
#'
#' @references
#'   \insertAllCited{}
#' @param fwcep Cepstral coefficients (numeric vector).
#' @param fs Sampling rate in Hz.
#' @param dftlen Length of the full spectrum (even whole number).
#' @return Numeric vector of the `dftlen / 2 + 1` magnitudes of the half spectrum.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_fwcep2hspec <- function(fwcep, fs, dftlen) {
  fn <- "fwcep2hspec"
  if (!is.numeric(fwcep) || !length(fwcep) || !all(is.finite(fwcep)) || sum(dim(fwcep) > 1) > 1) .fail(fn, "fwcep must be a finite numeric vector")
  fs <- .rate(fs, fn); dftlen <- .whole(dftlen, fn, "dftlen")
  if (dftlen < 2 || dftlen %% 2) .fail(fn, "dftlen must be an even whole number of at least 2")
  as.vector(cvp_fwcep2hspec_raw(as.double(fwcep), fs, dftlen))
}
