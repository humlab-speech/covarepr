# FFT error scales with the largest bin, so the absolute floor does too
near <- function(actual, expected) {
  peak <- max(c(0, Mod(expected)), na.rm = TRUE)
  expect_parity(actual, expected, abs = 1e-12 * peak)
}
test_that("FFT and correlation match MATLAB", {
  for (case in fx_cases("fft")) {
    f <- fx_load("fft", case)
    switch(f$fn,
      fft = near(cvp_fft(f$x, f$n), f$y),
      cfft = near(cvp_cfft(f$x, f$n), f$y),
      ifft = {
        near(cvp_ifft(as.complex(f$x)), as.complex(f$y))
        near(cvp_ifft_symmetric(as.complex(f$x)), f$sym)
      },
      xcorr = near(cvp_xcorr(f$x, f$y, f$maxlag, f$coeff == 1), f$r),
      fail("unknown fixture kind"))
  }
})
test_that("empty transforms do not crash", {
  expect_length(cvp_fft(numeric(0), 0), 0)
  expect_equal(cvp_fft(numeric(0), 4), complex(4))
})
test_that("'coeff' needs equal lengths, as in MATLAB", {
  expect_error(cvp_xcorr(1:5, 1:3, -1, TRUE), "xcorr: ")
})
