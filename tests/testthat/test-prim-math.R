test_that("conv, unique, nextpow2, toeplitz, poly, corrcoef match MATLAB", {
  for (case in fx_cases("math")) {
    f <- fx_load("math", case)
    switch(f$fn,
      conv = expect_parity(cvp_conv(f$a, f$b), f$y),
      unique = {
        u <- cvp_unique(f$x)
        expect_parity(u$c, f$c)
        expect_parity(u$ia, f$ia)
      },
      nextpow2 = expect_identical(as.numeric(cvp_nextpow2(f$n)), f$y),
      toeplitz = expect_parity(cvp_toeplitz(f$r), f$y),
      poly = expect_parity(cvp_poly(as.complex(f$r)), f$y),
      corrcoef = expect_parity(cvp_corrcoef2(f$x, f$y), f$r),
      fzero = NULL,  # own test below
      spectrogram = NULL,  # own test below
      fail("unknown fixture kind"))
  }
})
test_that("edge cases do not crash", {
  expect_length(cvp_conv(numeric(0), 1), 0)
  expect_length(cvp_unique(numeric(0))$c, 0)
  expect_equal(dim(cvp_toeplitz(numeric(0))), c(0, 0))
  expect_error(cvp_corrcoef2(1:3 + 0, 1:2 + 0), "corrcoef")
  expect_true(is.nan(cvp_corrcoef2(1, 1)))
  expect_equal(cvp_poly(complex(0)), 1 + 0i)
})

test_that("fzero follows MATLAB step for step", {
  for (case in grep("^fzero_", fx_cases("math"), value = TRUE)) {
    f <- fx_load("math", case)
    r <- cvp_fzero_test(f$name, f$x0, f$par)
    expect_identical(r$x, f$x, label = case)
    expect_identical(as.numeric(r$flag), f$flag, label = case)
    expect_parity(r$fval, f$fval, rel = 0, abs = 1e-15, label = paste(case, "fval"))
  }
  expect_error(cvp_fzero_test("cubic", c(0, 1), 0), "fzero: .*sign")
  expect_error(cvp_fzero_test("cos", c(1, 2, 3), 0), "fzero: ")
})

test_that("spectrogram matches MATLAB", {
  for (case in grep("^spectrogram_", fx_cases("math"), value = TRUE)) {
    f <- fx_load("math", case)
    r <- cvp_spectrogram(f$x, f$w, f$nov, f$nfft, f$fs)
    scale <- max(Mod(f$S))
    expect_parity(r$S, f$S, rel = 0, abs = 1e-12 * scale, label = paste(case, "S"))
    expect_parity(r$f, f$F, label = paste(case, "F"))
    expect_parity(r$t, f$T, label = paste(case, "T"))
  }
  expect_error(cvp_spectrogram(rep(0, 10), rep(1, 20), 10, 32, 1), "spectrogram: ")
})

test_that("fft_real output is exactly conjugate-symmetric and close to fft", {
  x <- sin(1:300 / 7) + (1:300) %% 5
  for (n in c(1000, 1001, 512, 2, 1)) {
    X <- cvp_fft_real(x, n)
    k <- seq_len((n - 1) %/% 2)
    expect_identical(X[n - k + 1], Conj(X[k + 1]))
    expect_equal(Im(X[1]), 0)
    expect_lt(max(Mod(X - cvp_fft(x, n))), 1e-9)
  }
})
