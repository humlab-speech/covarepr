# Argument checks for the exported functions. Errors start with the function name.
.fail <- function(fn, ...) stop(fn, ": ", ..., call. = FALSE)
.signal <- function(x, fn, name) {
  if (!is.numeric(x) || sum(dim(x) > 1) > 1) .fail(fn, name, " must be a numeric vector (one channel)")
  as.double(x)
}
.number <- function(v, fn, name) {
  if (!is.numeric(v) || length(v) != 1) .fail(fn, name, " must be a single number")
  as.double(v)
}
.rate <- function(fs, fn) {
  if (!is.numeric(fs) || length(fs) != 1 || !is.finite(fs) || fs <= 0) .fail(fn, "fs must be a positive number")
  as.double(fs)
}
.whole <- function(v, fn, name) {
  if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v != trunc(v) || abs(v) > .Machine$integer.max)
    .fail(fn, name, " must be a whole number")
  as.integer(v)
}
.flag <- function(v, fn, name) {
  if (!is.logical(v) || length(v) != 1 || is.na(v)) .fail(fn, name, " must be TRUE or FALSE")
  v
}
# Filter designs outside src/iir_tables.h are computed and may not reproduce MATLAB
.parity_warning <- function(result, fn, fs) {
  if (!result$tabulated)
    warning(fn, ": no tabulated filter design for fs = ", fs,
            " Hz; parity with MATLAB COVAREP is not established", call. = FALSE)
  result
}
# MATLAB's round: halves away from zero
.mround <- function(v) sign(v) * floor(abs(v) + 0.5)
# OpenMP threads for the C++ loops that use them: option covarepr.threads (default 2, CRAN's limit). Results do not
# depend on it.
.threads <- function() {
  n <- getOption("covarepr.threads", 2L)
  if (!is.numeric(n) || length(n) != 1 || !is.finite(n) || n < 1) stop("option covarepr.threads must be a positive whole number", call. = FALSE)
  as.integer(n)
}
