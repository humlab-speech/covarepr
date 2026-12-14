test_that("gba2hspec matches MATLAB", {
  for (case in fx_cases("gba")) {
    f <- fx_load("gba", case)
    b <- if (length(f$b)) f$b else NULL
    a <- if (length(f$a)) f$a else NULL
    if (f$multi == 1) { if (!is.null(b) && !is.matrix(b)) b <- matrix(b, nrow = 1); if (!is.null(a) && !is.matrix(a)) a <- matrix(a, nrow = 1) }
    run <- function() cvp_gba2hspec(as.vector(f$g), b, a, f$dftlen)
    if (f$fn == "error") { expect_error(run(), "^gba2hspec: ", info = case); next }
    expect_parity(run(), f$S, label = case)
  }
})
