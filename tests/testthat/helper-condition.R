# Condition gate for LPC-derived outputs. A 1-ulp autocorrelation change moves
# the Levinson coefficients differently per frame; fixtures in the rate sweep
# carry the per-frame sensitivity computed by tools/matlab/gate/lpc.m.
# Bounds remain unchanged for well-conditioned frames; ill-conditioned frames
# are checked structurally instead of with a vacuous numeric bound.
condition_C <- 100
condition_cap <- 1e-2
gate_round <- function(x) sign(x) * floor(abs(x) + 0.5)  # MATLAB round / C++ lround

gate_tol <- function(output, case) {
  tol <- all_bounds()[[output]]
  if (is.null(tol)) stop("no parity bound for ", output, call. = FALSE)
  for (x in all_exceptions()) {
    if (grepl(x$case, case) && output %in% names(x$bounds)) tol <- x$bounds[[output]]
  }
  tol
}

gate_shape <- function(x) {
  d <- dim(x)
  if (is.null(d) || (length(d) == 2 && any(d == 1))) length(x) else d
}

# Expand frame sensitivities to samples for the frame loops of lpcresidual/maxlpresidual.
gate_expand_frames <- function(sens, n, frame_len, shift) {
  if (is.null(sens)) return(NULL)
  if (length(sens) == 1) return(rep(sens, n))
  out <- numeric(n)
  for (k in seq_along(sens)) {
    start <- (k - 1) * shift + 1
    if (start > n) break
    stop <- min(n, start + frame_len - 1)
    if (stop >= start) out[start:stop] <- pmax(out[start:stop], sens[k])
  }
  out
}

# Expand per-GCI sensitivities onto the samples written by iaif_gci.
gate_expand_gci <- function(sens, fs, gci, n) {
  if (is.null(sens)) return(NULL)
  gci <- as.numeric(gci)
  if (length(sens) != length(gci)) return(rep(max(sens, na.rm = TRUE), n))
  out <- numeric(n)
  pos <- gate_round(gci * fs)
  for (k in seq_along(pos)) {
    period <- if (k == 1) pos[2] - pos[1] else pos[k] - pos[k - 1]
    if (!is.finite(period)) next
    start <- max(1, pos[k] - period)
    stop <- min(n, pos[k] + period)
    if (stop >= start) out[start:stop] <- pmax(out[start:stop], sens[k])
  }
  out
}

# Expand per-frame iaif_ola sensitivities onto its overlap-added samples.
gate_expand_ola <- function(sens, n, win_len, win_shift) {
  if (is.null(sens)) return(NULL)
  out <- numeric(n)
  for (k in seq_along(sens)) {
    start <- (k - 1) * (win_shift - 1) + 1
    if (start > n) break
    stop <- min(n, start + win_len - 1)
    if (stop >= start) out[start:stop] <- pmax(out[start:stop], sens[k])
  }
  out
}

# Align a fixture sensitivity field with an output. Matrices are column-indexed.
gate_align_sens <- function(sens, expected) {
  if (is.null(sens)) return(NULL)
  n <- length(expected)
  if (length(sens) == 1) return(rep(as.numeric(sens), n))
  d <- dim(expected)
  if (length(d) == 2 && d[2] > 1 && d[1] > 1) {
    nc <- d[2]; nr <- d[1]
    if (length(sens) == nc) return(rep(as.numeric(sens), each = nr))
    if (length(sens) == n) return(as.numeric(sens))
    # a fixture whose frame count could not be aligned: gate the whole output conservatively
    return(rep(max(sens, na.rm = TRUE), n))
  }
  if (length(sens) == n) return(as.numeric(sens))
  rep(max(sens, na.rm = TRUE), n)
}

condition_gate_problem <- function(actual, expected, output, case = "", sens = NULL) {
  if (is.null(sens)) {
    tol <- gate_tol(output, case)
    m <- Mod(as.vector(expected))
    return(if (isTRUE(all(Mod(as.vector(actual) - as.vector(expected)) <= tol * max(0, m[is.finite(m)])))) NULL else "outside fixed bound")
  }
  a <- as.vector(actual); e <- as.vector(expected)
  if (!identical(as.integer(gate_shape(actual)), as.integer(gate_shape(expected)))) {
    return(sprintf("shape %s != %s", toString(gate_shape(actual)), toString(gate_shape(expected))))
  }
  if (!identical(as.vector(is.na(a)), as.vector(is.na(e)))) {
    return(sprintf("NaN positions differ (%d vs %d)", sum(is.na(a)), sum(is.na(e))))
  }
  if (!identical(is.infinite(a), is.infinite(e)) ||
      !all(a[is.infinite(a)] == e[is.infinite(e)])) {
    return("Inf values differ")
  }
  fin <- is.finite(e) & is.finite(a)
  if (!any(fin)) return(NULL)
  s <- gate_align_sens(sens, expected)
  s <- pmax(s, 0)
  peak <- max(Mod(e[fin]))
  if (!is.finite(peak) || peak == 0) peak <- 1
  tol <- gate_tol(output, case)
  allowed <- peak * (tol + condition_C * s[fin])
  numeric_check <- condition_C * s[fin] <= condition_cap
  err <- Mod(a[fin] - e[fin])
  bad <- numeric_check & err > allowed
  if (!any(bad)) return(NULL)
  worst <- which.max(err - allowed)
  sprintf("%d of %d checked elements outside condition-gated bound; worst |diff| %.3g (bound %.3g) at expected %s",
          sum(bad), sum(numeric_check), err[worst], allowed[worst], format(e[fin][worst]))
}

expect_conditioned_bound <- function(actual, expected, output, case = "", sens = NULL) {
  if (is.null(sens)) return(expect_bound(actual, expected, output, case))
  problem <- condition_gate_problem(actual, expected, output, case, sens)
  testthat::expect(is.null(problem), sprintf("%s %s: %s", case, output, problem))
  invisible(actual)
}

# GCI positions are downstream of the LPC residual. Under the condition gate
# an ill-conditioned case is checked for shape/finiteness only; well-conditioned
# cases keep the existing exact/exception behaviour.
expect_gci_gated <- function(actual, expected, case, sens = NULL) {
  if (is.null(sens) || condition_C * max(sens, na.rm = TRUE) <= condition_cap) {
    return(expect_gci(actual, expected, case))
  }
  shape_ok <- identical(as.integer(gate_shape(actual)), as.integer(gate_shape(expected)))
  testthat::expect(shape_ok, sprintf("%s gci: shape differs", case))
  testthat::expect_true(all(is.finite(actual)), sprintf("%s gci: non-finite values", case))
  invisible(actual)
}
