test_that("windows, framing and DCT match MATLAB", {
  for (case in fx_cases("windows")) {
    f <- fx_load("windows", case)
    switch(f$fn,
      window = {
        expect_parity(cvp_blackman(f$n), f$blackman)
        expect_parity(cvp_hamming(f$n), f$hamming)
        expect_parity(cvp_hann(f$n), f$hann)
        expect_parity(cvp_hanning(f$n), f$hanning)
      },
      buffer = expect_parity(cvp_buffer_delay(f$x, f$p), f$y),
      enframe = {
        r <- cvp_enframe(f$x, f$win, f$inc)
        expect_parity(r$f, f$f)
        expect_parity(r$t, f$t)
      },
      dct = expect_parity(cvp_dct(f$x), f$y),
      idct = expect_parity(cvp_idct(f$x, f$n), f$y),
      fail("unknown fixture kind"))
  }
})
test_that("blackman ends are exactly zero, as MATLAB sets them", {
  expect_identical(cvp_blackman(401)[c(1, 401)], c(0, 0))
})
