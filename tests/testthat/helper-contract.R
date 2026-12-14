# Small deterministic signals and assertion helpers for contract/edge tests.
contract_expect_error <- function(expr, fn) {
  testthat::expect_error(expr, paste0("^", fn, ":"))
}

contract_vowel <- function(fs = 16000, dur = 0.25, f0 = 120) {
  n <- max(1L, round(dur * fs))
  pulses <- as.numeric(seq_len(n) %% round(fs / f0) == 0)
  r1 <- exp(-pi * 80 / fs)
  r2 <- exp(-pi * 90 / fs)
  x <- as.numeric(stats::filter(pulses, c(2 * r1 * cos(2 * pi * 700 / fs), -r1^2), method = "recursive"))
  as.numeric(stats::filter(x, c(2 * r2 * cos(2 * pi * 1200 / fs), -r2^2), method = "recursive"))
}

contract_sine <- function(fs = 16000, dur = 0.1, freq = 200, amp = 1, phase = 0) {
  n <- max(1L, round(dur * fs))
  amp * sin(2 * pi * freq * seq_len(n) / fs + phase)
}

contract_egg_wave <- function(fs = 16000, dur = 0.12, f0 = 125, oq = 0.6, noise = 0) {
  n <- max(1L, round(dur * fs))
  t <- (0:(n - 1)) / fs
  ph <- t * f0 - floor(t * f0)
  e <- numeric(n)
  open <- ph < oq
  e[open] <- (1 - cos(2 * pi * ph[open] / oq)) / 2
  e <- 1 - e
  smoothed <- numeric(n)
  for (k in 1:5) smoothed[k:n] <- smoothed[k:n] + (1 / 5) * e[1:(n - k + 1)]
  e <- smoothed
  if (noise > 0) e <- e + noise * stats::rnorm(n)
  e
}

contract_expect_finite <- function(x, info = NULL) {
  testthat::expect_true(all(is.finite(x)), info = info)
}

contract_expect_shape <- function(x, nrow, ncol, info = NULL) {
  testthat::expect_identical(dim(as.matrix(x)), c(as.integer(nrow), as.integer(ncol)), info = info)
}
