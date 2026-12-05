# roots are ill-conditioned and their order is irrelevant to the callers: match each to its nearest
match_roots <- function(actual, expected) {
  if (length(actual) != length(expected) || !length(expected)) return(actual)
  out <- complex(length(expected))
  left <- actual
  for (i in seq_along(expected)) {
    j <- which.min(Mod(left - expected[i]))
    out[i] <- left[j]
    left <- left[-j]
  }
  out
}
test_that("roots, fminbnd and k-means match MATLAB", {
  for (case in fx_cases("opt")) {
    f <- fx_load("opt", case)
    switch(f$fn,
      roots = expect_parity(match_roots(cvp_roots(f$c), as.complex(f$r)), as.complex(f$r), rel = 1e-8, abs = 1e-10),
      fminbnd = {
        r <- cvp_fminbnd_test(f$name, f$lo, f$hi, f$tolx, f$maxiter)
        expect_parity(r$x, f$x, rel = 0, abs = 1e-12)
        expect_parity(r$fval, f$fval, abs = 1e-12)
        expect_equal(r$exitflag, f$flag)
      },
      kmeans = expect_parity(cvp_kmeans_start(f$X, f$start), f$C),
      fail("unknown fixture kind"))
  }
})
