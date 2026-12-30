# cvp::sum must reproduce MATLAB R2025b's sum order: in order below 44 elements, four accumulators below 89000,
# 4096-element blocks above (MATLAB with one computational thread). Fixture: tools/matlab/fx_numerics_sum.m.
sum_inputs <- function(N) {
  x <- matrix(0, N, 2)
  for (k in 1:2) {
    s <- 12345 + 54321 * (k - 1)
    for (i in seq_len(N)) {
      s <- (16807 * s) %% 2147483647
      x[i, k] <- (s - 2^30) * 2^((s %% 25) - 42)
    }
  }
  x
}

test_that("sum is bit-identical to MATLAB at every probed length", {
  d <- fx_load("numerics", "numerics_sum")
  n <- as.integer(d$n)
  x <- sum_inputs(max(n))
  expect_identical(x[1:8, ], matrix(as.numeric(d$x_head), 8, 2), label = "regenerated inputs")
  got1 <- vapply(n, function(m) covarepr:::cvp_sum_raw(x[seq_len(m), 1]), 0)
  got2 <- vapply(n, function(m) covarepr:::cvp_sum_raw(x[seq_len(m), 2]), 0)
  expect_identical(got1, as.numeric(d$sum1))
  expect_identical(got2, as.numeric(d$sum2))
  # the probe is discriminating: R's in-order sum differs from MATLAB for most lengths >= 44
  naive <- vapply(n, function(m) { s <- 0; for (v in x[seq_len(m), 1]) s <- s + v; s }, 0)
  expect_gt(sum(naive != as.numeric(d$sum1)), sum(n >= 44) / 2)
})

test_that("sin_analysis normalises sum(win) with the MATLAB order", {
  w <- covarepr:::cvp_blackman(345)
  expect_identical(covarepr:::.winnorm(w, "sum(win)"), w / covarepr:::cvp_sum_raw(w))
  expect_identical(covarepr:::.winnorm(w, "sqrt(sum(win^2))"), w / sqrt(covarepr:::cvp_sum_raw(w^2)))
  expect_identical(covarepr:::.winnorm(w, ""), w)
})
