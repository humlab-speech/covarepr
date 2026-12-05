# Filter designs outside src/iir_tables.h are computed and may not reproduce MATLAB
.parity_warning <- function(result, fn, fs) {
  if (!result$tabulated)
    warning(fn, ": no tabulated filter design for fs = ", fs, " Hz; parity with MATLAB is not established",
            call. = FALSE)
  result
}

cvp_polarity_reskew <- function(s, fs, use_maxlpresidual = FALSE) {
  .parity_warning(cvp_polarity_reskew_raw(s, fs, use_maxlpresidual), "polarity_reskew", fs)$polarity
}
