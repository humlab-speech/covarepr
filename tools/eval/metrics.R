# Accuracy metrics against EGG ground truth.
# gci_metrics: identification measures of Drugman et al. (2012), IEEE TASLP 20(3):
#   per voiced reference closure the larynx cycle is the span half way to its neighbours; exactly one
#   estimate in it = identified, none = miss, several = false alarm. For identified closures the timing
#   error is est - ref; the median error is the speech-EGG delay (`lag`) and is removed first.
#   idr, miss, fa: fractions of voiced reference cycles; ida_acc: identified closures within tol of
#   the lag-corrected reference; ida_sd: sd of the timing error in ms.
gci_metrics <- function(est, ref, tol = 0.00025, max_period = 1 / 50, remove_lag = TRUE) {
  est <- sort(est); ref <- sort(ref)
  n <- length(ref)
  gap_prev <- c(Inf, diff(ref)); gap_next <- c(diff(ref), Inf)
  voiced <- pmin(gap_prev, gap_next) <= max_period
  lo <- ref - pmin(gap_prev, max_period) / 2; hi <- ref + pmin(gap_next, max_period) / 2
  cnt <- findInterval(hi, est, left.open = TRUE) - findInterval(lo, est, left.open = TRUE)
  cnt[!voiced] <- NA
  hit <- which(cnt == 1)
  err <- est[findInterval(hi[hit], est, left.open = TRUE)] - ref[hit]
  lag <- if (remove_lag && length(err)) stats::median(err) else 0
  nv <- sum(voiced)
  list(idr = sum(cnt == 1, na.rm = TRUE) / nv, miss = sum(cnt == 0, na.rm = TRUE) / nv,
       fa = sum(cnt > 1, na.rm = TRUE) / nv,
       ida_acc = if (length(err)) mean(abs(err - lag) <= tol) else NA_real_,
       ida_sd = if (length(err) > 1) 1000 * stats::sd(err - lag) else NA_real_,
       lag = lag, n_ref = nv)
}
# F0 errors of frames (est_t seconds, est_f0 Hz; est_voiced optional 0/1) against the EGG interval track.
#   gross: share of frames voiced in both with F0 more than 20 % off; fine_cents: RMS error in cents of the
#   others; vuv_error: share of frames whose voicing differs from the EGG's. Frames are compared with the
#   reference interval they fall in (ref_t are interval mid-times, ref_f0 NA = unvoiced).
f0_errors <- function(est_t, est_f0, ref_t, ref_f0, est_voiced = rep(1, length(est_t))) {
  half <- c(diff(ref_t) / 2, Inf)
  j <- findInterval(est_t, ref_t)                   # last ref_t <= est_t
  j[j < 1] <- NA
  cur <- ref_f0[j]                                  # inside interval j when within its half-span
  inside <- !is.na(j) & (est_t - ref_t[pmax(j, 1)]) <= pmax(half[pmax(j, 1)], 1 / 50)
  r <- ifelse(inside, cur, NA_real_)
  rv <- !is.na(r); ev <- est_voiced == 1
  both <- rv & ev
  rel <- abs(est_f0[both] - r[both]) / r[both]
  fine <- rel <= 0.2
  list(gross = if (any(both)) mean(!fine) else NA_real_,
       fine_cents = if (any(fine)) sqrt(mean((1200 * log2(est_f0[both][fine] / r[both][fine]))^2)) else NA_real_,
       vuv_error = mean(rv != ev), n = sum(both))
}
