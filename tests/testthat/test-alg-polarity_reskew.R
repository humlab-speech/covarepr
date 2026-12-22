test_that("polarity_reskew matches MATLAB", {
  for_cases("polarity_reskew", function(x, fs, f) {
    if (f$negate == 1) x <- -x
    expect_identical(cvp_polarity_reskew(x, fs, f$maxlp == 1), as.numeric(f$polarity), info = f$case)
  })
})
test_that("an untabulated sampling rate is flagged", {
  set.seed(1)
  expect_warning(cvp_polarity_reskew(rnorm(12000), 12000), "parity")
})
test_that("50 kHz (Saarbruecken Voice Database) uses MATLAB's tabulated design", {
  set.seed(1)
  expect_no_warning(cvp_polarity_reskew(rnorm(12000), 50000))
})
