# MATLAB works along the first non-singleton dimension, so a 1-by-N input gives the transpose of
# the column result (which the other test files compare with MATLAB).
test_that("1-by-N input is processed along the row", {
  x <- fx_load("filter", "filter_preemph")$x[1:200]
  row <- matrix(x, 1)
  d <- cvp_butter(4, 0.1)
  as_row <- function(v) matrix(v, 1)
  expect_identical(cvp_filter(d$b, d$a, row), as_row(cvp_filter(d$b, d$a, x)))
  expect_identical(cvp_filtfilt(d$b, d$a, row), as_row(cvp_filtfilt(d$b, d$a, x)))
  expect_identical(cvp_medfilt1(row, 11), as_row(cvp_medfilt1(x, 11)))
  expect_identical(cvp_dct(row), as_row(cvp_dct(as.matrix(x))))
  expect_identical(cvp_idct(row, 257), as_row(cvp_idct(as.matrix(x), 257)))
  expect_identical(cvp_lpc(row, 12), cvp_lpc(x, 12))
})
