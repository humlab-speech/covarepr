# Error statistics used by the parity report and the tests. Pure base R: no testthat dependency,
# so tools/parity/report.R can source it without loading the test framework.
parity_stats <- function(actual, expected) {
  a <- as.vector(actual)
  e <- as.vector(expected)
  n <- length(e)
  if (length(a) != n) {
    return(data.frame(n = n, n_diff = NA_integer_, bit_exact = NA_real_,
                      max_rel_peak = NA_real_, p99 = NA_real_, max_abs = NA_real_,
                      note = "shape", stringsAsFactors = FALSE))
  }
  na_a <- is.na(a)
  na_e <- is.na(e)
  na_diff <- sum(na_a != na_e)
  both <- !na_a & !na_e
  finite <- both & is.finite(a) & is.finite(e)
  inf <- both & (is.infinite(a) | is.infinite(e))
  inf_diff <- sum(!(a[inf] == e[inf]))
  value_diff <- sum(a[finite] != e[finite])
  peak <- if (any(is.finite(e))) max(abs(e[is.finite(e)])) else 0
  denom <- if (peak > 0) peak else 1
  err <- if (any(finite)) abs(a[finite] - e[finite]) / denom else numeric(0)
  bit <- ifelse(na_a & na_e, TRUE, ifelse(na_a | na_e, FALSE, a == e))
  data.frame(
    n = n,
    n_diff = na_diff + value_diff + inf_diff,
    bit_exact = mean(bit),
    max_rel_peak = if (length(err)) max(err) else 0,
    p99 = if (length(err)) as.numeric(stats::quantile(err, 0.99, names = FALSE)) else 0,
    max_abs = if (length(err)) max(abs(a[finite] - e[finite])) else 0,
    note = "",
    stringsAsFactors = FALSE
  )
}

parity_stats_row <- function(group, case, tier, fs, signal, output, actual, expected, bound = NA_real_) {
  s <- parity_stats(actual, expected)
  data.frame(
    group = group, case = case, tier = tier, fs = fs, signal = signal,
    output = output, n = s$n, n_diff = s$n_diff, bit_exact = s$bit_exact,
    max_rel_peak = s$max_rel_peak, p99 = s$p99, max_abs = s$max_abs,
    bound = bound,
    headroom = if (is.finite(s$max_rel_peak) && s$max_rel_peak > 0 && is.finite(bound) && bound > 0) {
      bound / s$max_rel_peak
    } else NA_real_,
    note = s$note,
    stringsAsFactors = FALSE
  )
}
