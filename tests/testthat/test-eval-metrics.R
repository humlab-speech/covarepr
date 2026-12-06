eval_dir <- testthat::test_path("..", "..", "tools", "eval")   # tools/ is not part of the built package
skip_if_not(dir.exists(eval_dir), "tools/eval not available")
source(file.path(eval_dir, "egg_reference.R"), local = TRUE)
source(file.path(eval_dir, "metrics.R"), local = TRUE)

ref <- seq(0.1, 1.1, by = 1 / 120)
test_that("a perfect estimate identifies every closure", {
  m <- gci_metrics(ref, ref)
  expect_equal(c(m$idr, m$miss, m$fa, m$ida_acc), c(1, 0, 0, 1))
})
test_that("dropped and doubled closures are counted", {
  m <- gci_metrics(ref[-seq(5, length(ref), by = 10)], ref)
  expect_equal(m$miss, 0.1, tolerance = 0.02)
  d <- gci_metrics(sort(c(ref, ref + 0.002)), ref)
  expect_equal(d$fa, 1, tolerance = 0.02)
  expect_equal(d$idr, 0, tolerance = 0.02)
})
test_that("a constant delay is reported as lag and removed", {
  m <- gci_metrics(ref + 0.0005, ref)
  expect_equal(m$lag, 0.0005, tolerance = 1e-9)
  expect_equal(m$ida_acc, 1)
  expect_equal(gci_metrics(ref + 0.0005, ref, remove_lag = FALSE)$ida_acc, 0)
})
test_that("F0 errors separate gross errors, fine error and voicing", {
  rt <- ref[-length(ref)] + 1 / 240; rf <- rep(120, length(rt))
  t <- seq(0.2, 1, by = 0.01)
  e <- f0_errors(t, rep(120, length(t)), rt, rf)
  expect_equal(c(e$gross, e$fine_cents, e$vuv_error), c(0, 0, 0))
  e2 <- f0_errors(t, c(240, rep(120, length(t) - 1)), rt, rf)   # octave error in one frame
  expect_equal(e2$gross, 1 / length(t))
  e3 <- f0_errors(t, rep(120, length(t)), rt, rf, est_voiced = rep(0, length(t)))
  expect_equal(e3$vuv_error, 1)
})

fs <- 50000
synthetic_egg <- function(f0 = 120, dur = 1, sign = 1) {
  ph <- (seq_len(round(dur * fs)) / fs * f0) %% 1
  sign * ifelse(ph < 0.05, ph / 0.05, 1 - (ph - 0.05) / 0.95)   # fast closing, slow opening
}
test_that("closures and F0 are recovered from a synthetic EGG", {
  r <- egg_reference(synthetic_egg(), fs)
  truth <- seq(0, 0.99, by = 1 / 120) + 0.025 / 120
  truth <- truth[truth > 0.05 & truth < 0.95]
  m <- gci_metrics(r$gci, truth)
  expect_gt(m$idr, 0.95); expect_lt(m$fa, 0.02)
  expect_lt(abs(m$lag), 0.0005)
  expect_equal(stats::median(r$f0, na.rm = TRUE), 120, tolerance = 0.01)
  expect_equal(r$egg_polarity, 1)
})
test_that("an inverted EGG gives the same closures and says so", {
  a <- egg_reference(synthetic_egg(), fs); b <- egg_reference(synthetic_egg(sign = -1), fs)
  expect_equal(b$egg_polarity, -1)
  expect_equal(b$gci, a$gci, tolerance = 1e-3)
})
test_that("a flat EGG is refused", expect_error(egg_reference(rep(0.1, fs), fs), "flat EGG"))
