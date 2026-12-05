# Column-wise primitives: a plain vector stays a plain vector
.columnwise <- function(x, fun, ...) {
  r <- fun(..., as.matrix(x))
  if (is.null(dim(x))) as.vector(r) else r
}
cvp_filter <- function(b, a, x) .columnwise(x, cvp_filter_mat, b, a)
cvp_filtfilt <- function(b, a, x) .columnwise(x, cvp_filtfilt_mat, b, a)
cvp_medfilt1 <- function(x, n) .columnwise(x, function(m) cvp_medfilt1_mat(m, n))
cvp_lpc <- function(x, p) cvp_lpc_mat(as.matrix(x), p)
