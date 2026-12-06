# Ground truth from an electroglottogram: glottal closure instants (GCI) and F0.
# egg_reference(egg, fs, f0min, f0max) -> list(gci, f0, f0_t, egg_polarity)
#   gci   closure instants in seconds (positive peaks of the smoothed derivative, closing = steepest rise)
#   f0    F0 in Hz of each closed-to-closed interval; f0_t its mid-time in seconds (NA stretches are unvoiced)
#   egg_polarity  -1 if the EGG was recorded with contact area falling (the signal was flipped), else 1
# Limits: needs a clean, non-flat EGG; closures weaker than 30 % of their neighbours are dropped.
egg_reference <- function(egg, fs, f0min = 50, f0max = 500) {
  egg <- as.numeric(egg)
  if (!is.finite(stats::sd(egg)) || stats::sd(egg) < 1e-6) stop("egg_reference: flat EGG channel")
  smooth <- function(v, n) as.numeric(stats::filter(v, rep(1 / n, n), sides = 2, circular = FALSE))
  y <- egg - smooth(egg, 2 * round(0.02 * fs) + 1)           # drop slow baseline movement
  y[is.na(y)] <- 0
  L <- max(3, 2 * round(0.0001 * fs) + 1)                      # ~0.2 ms Hann kernel
  k <- 0.5 - 0.5 * cos(2 * pi * (seq_len(L)) / (L + 1)); k <- k / sum(k)
  d <- c(0, diff(as.numeric(stats::filter(y, k, sides = 2))))
  d[is.na(d)] <- 0
  e <- min(length(d), round(0.02 * fs) + L); d[c(seq_len(e), length(d) - seq_len(e) + 1)] <- 0   # filter edges
  d3 <- mean(((d - mean(d)) / stats::sd(d))^3)
  polarity <- if (d3 < 0) -1 else 1                            # sharp closing gives positive skew
  d <- polarity * d
  w <- floor(0.5 * fs / f0max)
  cand <- which(d[-c(1, length(d))] > d[-c(length(d) - 1, length(d))] & d[-c(1, length(d))] >= d[-c(1, 2)] & d[-c(1, length(d))] > 0) + 1
  keep <- vapply(cand, function(i) d[i] >= max(d[max(1, i - w):min(length(d), i + w)]), logical(1))
  p <- cand[keep]; h <- d[p]
  near <- vapply(seq_along(p), function(j) max(h[abs(p - p[j]) <= 0.05 * fs]), numeric(1))
  p <- p[h >= 0.3 * near & h >= 0.05 * max(h)]
  alive <- rep(TRUE, length(p))                                 # peaks closer than a period at f0max: keep the largest
  h <- d[p]
  for (j in order(h, decreasing = TRUE)) {
    if (!alive[j]) next
    alive[abs(p - p[j]) < 0.8 * fs / f0max & seq_along(p) != j] <- FALSE
  }
  p <- p[alive]
  gci <- (p - 1) / fs
  dt <- diff(gci)
  ok <- dt >= 1 / f0max & dt <= 1 / f0min
  list(gci = gci, f0 = ifelse(ok, 1 / dt, NA_real_), f0_t = gci[-length(gci)] + dt / 2, egg_polarity = polarity)
}
