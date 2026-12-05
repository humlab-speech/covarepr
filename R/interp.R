# extrap = NA is MATLAB's default: spline extrapolates unless a fill value is given
cvp_interp1 <- function(x, y, xi, method = "linear", extrap = NA, fill = NaN) {
  if (is.na(extrap)) extrap <- method == "spline" && missing(fill)
  fun <- if (is.complex(y)) cvp_interp1_cplx else cvp_interp1_real
  fun(x, y, xi, method, extrap, fill)
}
