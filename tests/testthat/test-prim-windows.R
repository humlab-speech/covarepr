test_that("windows, framing and DCT match MATLAB", {
  for (case in fx_cases("windows")) {
    f <- fx_load("windows", case)
    switch(f$fn,
       window = {
         expect_identical(as.numeric(cvp_blackman(f$n)), as.numeric(f$blackman))
         expect_identical(as.numeric(cvp_hamming(f$n)), as.numeric(f$hamming))
         expect_identical(as.numeric(cvp_hann(f$n)), as.numeric(f$hann))
         expect_identical(as.numeric(cvp_hanning(f$n)), as.numeric(f$hanning))
       },
       buffer = expect_identical(as.numeric(cvp_buffer_delay(f$x, f$p)), as.numeric(f$y)),
       enframe = {
         r <- cvp_enframe(f$x, f$win, f$inc)
         expect_identical(as.numeric(r$f), as.numeric(f$f))
         expect_identical(as.numeric(r$t), as.numeric(f$t))
       },
       # DCT uses a matrix product; MATLAB's FFT-based DCT differs by 2.7e-15 (dct) / 6.7e-16 (idct) on these cases.
       dct = expect_bound(cvp_dct(f$x), f$y, "dct", f$case),
       idct = expect_bound(cvp_idct(f$x, f$n), f$y, "idct", f$case),
      fail("unknown fixture kind"))
  }
})
 test_that("blackman ends are exactly zero, as MATLAB sets them", {
   expect_identical(cvp_blackman(401)[c(1, 401)], c(0, 0))
 })

test_that("window lengths 0, 1, 2 and negative errors match MATLAB", {
  for (fn in list(cvp_blackman, cvp_hamming, cvp_hann, cvp_hanning)) {
    expect_length(fn(0L), 0L)
    expect_identical(as.numeric(fn(1L)), 1)
    expect_length(fn(2L), 2L)
    expect_error(fn(-1L), "window: negative length")
  }
  expect_identical(as.numeric(cvp_blackman(2L)), c(0, 0))
  expect_identical(as.numeric(cvp_hann(2L)), c(0, 0))
  expect_equal(as.numeric(cvp_hamming(2L)), c(0.08, 0.08), tolerance = 1e-15)
})
