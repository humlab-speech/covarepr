test_that("linear prediction matches MATLAB", {
  for (case in fx_cases("lpc")) {
    f <- fx_load("lpc", case)
    if (f$fn == "error") {
      expect_error(cvp_lpc(f$x, f$p), "lpc: ")
      next
    }
    if (f$fn == "autocorr") {
      X <- cvp_fft(f$x, 1024)
      r <- Re(cvp_ifft(as.complex(Mod(X)^2)))[1:47] / 400
      expect_parity(r, f$r, abs = 1e-15 * f$r[1])
      next
    }
    r <- if (f$fn == "lpc") cvp_lpc(f$x, f$p) else cvp_levinson(f$x, f$p)
    # High orders are ill-conditioned: perturbing the autocorrelation by 1 ulp (which is all it
    # differs from MATLAB's) moves a by 3e-12 at order 12, 4e-11 at order 20 and 6e-9 at order 46
    loose <- if (f$fn == "lpc" && f$p >= 40) 5e-8 else if (f$fn == "lpc" && f$p >= 20) 2e-10 else 1e-12
    expect_parity(r$a, f$a, abs = loose)
    expect_parity(r$e, f$e)
  }
})
test_that("digital silence gives NaN coefficients without crashing", {
  r <- cvp_lpc(numeric(400), 12)
  expect_true(all(is.nan(r$a[-1])))
})
test_that("levinson is bit-exact given MATLAB's autocorrelation", {
  for (case in fx_cases("levinson_frames")) {
    f <- fx_load("levinson_frames", case)
    for (k in seq_len(ncol(f$r))) {
      r <- cvp_levinson(f$r[, k], f$p)
      expect_identical(as.vector(r$a), f$a[k, ], info = paste(case, k))
      expect_identical(as.vector(r$e), f$e[k], info = paste(case, k))
    }
  }
})
