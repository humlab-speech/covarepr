# Signal-level versions of COVAREP's feature_extraction scripts (plan M6). The MATLAB scripts read every
# wav file of a directory and save a .mat; here the computation takes a signal and returns the features.

.fs_grid <- function(n, fs, sample_rate) .colon(.mround(sample_rate / 2 * fs), .mround(sample_rate * fs), n)
.interp_rows <- function(M, n, grid) {
  # MATLAB: interp1(round(linspace(1, n, nrow(M))), M(:, m), grid) per column, NaN outside
  x <- .mround(seq(1, n, length.out = nrow(M)))
  vapply(seq_len(ncol(M)), function(m) cvp_interp1(x, M[, m], grid, "linear"), numeric(length(grid)))
}

#' Formant tracks and vowel space of a signal
#'
#' Corrects the polarity, tracks the formants with the chirp group delay zero-phase method
#' (`cvp_formant_cgdzp`, 30 ms frames) and computes the vowel space of the first two formants
#' (`cvp_get_vowel_space`). COVAREP's `COVAREP_formant_extraction` does this for every wav file of a
#' directory and saves the result as a .mat file.
#' @param x Signal (vector).
#' @param fs Sampling rate in Hz.
#' @param sample_rate Step of the output in seconds (default 0.01).
#' @return A list with `formants` (one row per output time, NaN replaced by 0, as COVAREP saves them),
#'   `vowelSpace` and `time` (the sample indices, 1-based, of the output rows).
#' @export
cvp_covarep_formant_extraction <- function(x, fs, sample_rate = 0.01) {
  fn <- "COVAREP_formant_extraction"
  x <- .signal(x, fn, "x"); fs <- .rate(fs, fn); sample_rate <- .number(sample_rate, fn, "sample_rate")
  if (!(sample_rate > 0)) .fail(fn, "sample_rate must be positive")
  grid <- .fs_grid(length(x), fs, sample_rate)
  x <- cvp_polarity_reskew(x, fs) * x
  fp <- cvp_formant_cgdzp(x, fs, 30, sample_rate * 1000)$formantPeaks
  if (!length(fp)) .fail(fn, "the signal is shorter than one analysis frame")
  fi <- .interp_rows(as.matrix(fp), length(x), grid)
  vs <- cvp_get_vowel_space(fi[, 1:2, drop = FALSE], gender = 1)$ratio
  fi[is.na(fi)] <- 0
  list(formants = fi, vowelSpace = vs, time = grid)
}
