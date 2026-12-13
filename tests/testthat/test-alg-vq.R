test_that("peakslope matches MATLAB", {
  for_cases("peakslope", function(x, fs, f) {
    r <- cvp_peakslope(x, fs)
    expect_parity(r[, 1], f$PS[, 1], label = paste(f$case, "time"))
    expect_parity(r[, 2], f$PS[, 2], label = paste(f$case, "slope"))
  })
})
test_that("mdq matches MATLAB", {
  for_cases("mdq", function(x, fs, f) {
    r <- cvp_mdq(x, fs, f$GCI)
    expect_parity(r[, 1], f$M[, 1], rel = 0, abs = 0, label = paste(f$case, "time"))
    expect_parity(r[, 2], f$M[, 2], label = paste(f$case, "mdq"))
  })
})
test_that("argument errors are named", {
  expect_error(cvp_peakslope("a", 16000), "^peakslope: ")
  expect_error(cvp_mdq(rnorm(100), 16000, c(0.1, NA)), "^mdq: ")
  expect_error(cvp_peakslope(rnorm(100), 10), "^peakslope: sampling rate too low")
})

test_that("cpp matches MATLAB", {
  for_cases("cpp", function(x, fs, f) {
    r <- cvp_cpp(x, fs, f$smooth == 1, f$norm)
    expect_parity(r[, 2], f$C[, 2], rel = 0, abs = 0, label = paste(f$case, "sample"))
    expect_bound(r[, 1], f$C[, 1], "cpp", f$case)
  })
})
