.cplx_vec <- function(x, fn, name) {
  if (!(is.numeric(x) || is.complex(x)) || sum(dim(x) > 1) > 1) .fail(fn, name, " must be a numeric or complex vector")
  as.complex(x)
}

#' Circular colour map
#'
#' A 64-row RGB map for displaying phase from `-pi` to `pi`.
#' @return A 64-by-3 matrix of red, green and blue in `[0, 1]`.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_circmap <- function() cvp_circmap_raw()

#' Wrapped normal distribution
#'
#' Density and distribution function of the normal distribution wrapped around
#' the circle, summing `2N + 1` periods. The distribution function is not
#' normalised at the left edge: it equals the cdf of a wrapped normal evaluated at
#' `x` with the integer offset `N` removed, as in COVAREP.
#' @param x Angles in radians (vector or matrix).
#' @param m,s Mean and standard deviation (single numbers).
#' @param N Number of periods on each side.
#' @return Same shape as `x`.
#' @name wrappednorm
NULL

#' @rdname wrappednorm
#' @export
cvp_wrappednormpdf <- function(x, m, s, N = 10) {
  fn <- "wrappednormpdf"
  cvp_wrappednormpdf_raw(as.matrix(x), .number(m, fn, "m"), .number(s, fn, "s"), .number(N, fn, "N")) |> .like(x)
}
#' @rdname wrappednorm
#' @export
cvp_wrappednormcdf <- function(x, m, s, N = 10) {
  fn <- "wrappednormcdf"
  cvp_wrappednormcdf_raw(as.matrix(x), .number(m, fn, "m"), .number(s, fn, "s"), .number(N, fn, "N")) |> .like(x)
}
.like <- function(r, x) if (is.null(dim(x))) as.vector(r) else r

#' Wrapped normal parameters from angles
#'
#' Mean direction and spread (standard deviation of the wrapped normal) from the
#' mean resultant vector of the angles.
#' @param angles Angles in radians. A vector is one column, so it is averaged as a
#'   whole (MATLAB would leave a row vector unaveraged with `dim = 1`).
#' @param dim `1` average down the columns, `2` along the rows.
#' @return A list with `m` and `s`, one value per column (row).
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_wrappednormestim <- function(angles, dim = 1) {
  fn <- "wrappednormestim"
  if (!is.numeric(angles)) .fail(fn, "angles must be numeric")
  cvp_wrappednormestim_raw(as.matrix(angles), .whole(dim, fn, "dim"))
}

#' Random wrapped normal angles
#'
#' Draws by inverting the numerically integrated wrapped normal cdf at uniform
#' random numbers (R's generator; `set.seed` applies). The cdf takes about a
#' second to compute; `pregen = TRUE` keeps an inverse table for the session.
#' @param mu,sigma Mean and standard deviation.
#' @param n Number of draws.
#' @param pregen Use the cached inverse-cdf table (coarser, much faster after the first call).
#' @return Angles in `[-pi, pi]`.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_wrappednormrnd <- function(mu, sigma, n, pregen = FALSE) {
  fn <- "wrappednormrnd"
  cvp_wrappednormrnd_raw(.number(mu, fn, "mu"), .number(sigma, fn, "sigma"), .whole(n, fn, "n"), .flag(pregen, fn, "pregen"), numeric(0))
}

#' Spectrum of a time delay
#'
#' The complex factor that delays a signal by `delay` samples, on `dftlen` bins in
#' FFT order (the bin at Nyquist of an even length is the sign of its real part).
#' @param delay Delay in samples, a single number.
#' @param dftlen Number of bins.
#' @return A complex vector of length `dftlen`.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_delay2spec <- function(delay, dftlen) {
  fn <- "delay2spec"
  cvp_delay2spec_raw(.number(delay, fn, "delay"), .number(dftlen, fn, "dftlen"))
}

#' Half spectrum of a full spectrum
#'
#' @param S Full spectrum of even length.
#' @return The first `length(S) / 2 + 1` bins. An odd length is an error, as in
#'   MATLAB, where the odd branch assigns the wrong variable.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_spec2hspec <- function(S) {
  fn <- "spec2hspec"
  r <- cvp_spec2hspec_raw(.cplx_vec(S, fn, "S"))
  if (is.complex(S)) r else Re(r)
}

#' Replace zeros by tiny random values
#'
#' Zeros become `eps` times a uniform random number, to keep logarithms finite.
#' @param x Numeric vector.
#' @return `x` with zeros replaced (R's generator; `set.seed` applies).
#' @family spectrum and wrapped-normal utilities
#' @keywords internal
#' @export
cvp_replacezeros <- function(x) {
  fn <- "replacezeros"
  cvp_replacezeros_raw(.signal(x, fn, "x"), numeric(0))
}

#' Spectrum of the time derivative
#'
#' The factor `i * 2 * pi * f` on a `dftlen`-point spectrum. COVAREP quirks, both
#' reproduced: for even `dftlen` the half spectrum is conjugated (`hspec2spec`
#' transposes a column with `'`), so the factor is `-i * 2 * pi * f` with a zero at
#' Nyquist; for odd `dftlen` the mirrored half is not conjugated.
#' @param dftlen Number of bins.
#' @param fs Sampling rate in Hz.
#' @return A complex vector.
#' @family spectrum and wrapped-normal utilities
#' @export
cvp_spec_derivative <- function(dftlen, fs) {
  fn <- "spec_derivative"
  cvp_spec_derivative_raw(.number(dftlen, fn, "dftlen"), .rate(fs, fn))
}

#' Minimum-phase spectra by the real cepstrum
#'
#' Minimum-phase version of a spectrum with the same magnitude. `hspec2minphaseloghspec`
#' returns the log of the half spectrum, `hspec2minphasehspec` the half spectrum,
#' `spec2minphasespec` works on a full spectrum.
#' @param X Half spectrum (`hspec2*`) or full spectrum (`spec2*`), numeric or complex.
#' @return Complex vector; `cvp_spec2minphasespec` a list with `M` and its log `lM`.
#' @name minphase
NULL

#' @rdname minphase
#' @export
cvp_hspec2minphaseloghspec <- function(X) cvp_hspec2minphaseloghspec_raw(.cplx_vec(X, "hspec2minphaseloghspec", "X"))
#' @rdname minphase
#' @export
cvp_hspec2minphasehspec <- function(X) cvp_hspec2minphasehspec_raw(.cplx_vec(X, "hspec2minphasehspec", "X"))
#' @rdname minphase
#' @export
cvp_spec2minphasespec <- function(X) cvp_spec2minphasespec_raw(.cplx_vec(X, "spec2minphasespec", "X"))
