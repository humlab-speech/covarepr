test_that("fcht and fchtgram match MATLAB", {
  for (case in fx_cases("fcht")) {
    f <- fx_load("fcht", case)
    xin <- if (!is.null(f$sig)) as.vector(f$sig) else as.vector(f$x)
    if (startsWith(case, "g_")) {
      run <- function() suppressWarnings(cvp_fchtgram(xin, as.vector(f$win), f$noverlap, f$dftlen, f$fs, f$f0s))
      if (f$fn == "error") { expect_error(run(), "^fchtgram: ", info = case); next }
      r <- run()
      expect_parity(r$X, f$X, label = paste(case, "X"))
      for (k in c("F", "T", "as")) expect_parity(r[[k]], as.vector(f[[k]]), label = paste(case, k))
    } else {
      run <- function() suppressWarnings(cvp_fcht(xin, f$ahat, if (f$N > 0) f$N else length(xin), as.vector(f$ks)))
      if (f$fn == "error") { expect_error(run(), "^fcht: ", info = case); next }
      expect_parity(run(), as.vector(f$X), label = case)
    }
  }
})
test_that("fcht warns when the focal point is inside the window", {
  expect_warning(cvp_fcht(rep(1, 50), 0.5), "focal point")
})
