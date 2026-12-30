test_that("drugmanunwrapping matches MATLAB", {
  for (case in fx_cases("unwrap")) {
    f <- fx_load("unwrap", case)
    run <- function() suppressMessages(covarepr:::cvp_drugman_unwrapping_raw(as.vector(f$x), f$Nfft, as.vector(f$u)))$ph
    if (f$fn == "error") { expect_error(run(), "^drugmanunwrapping: ", info = case); next }
    expect_parity(run(), as.vector(f$ph), label = case)
  }
})
test_that("exported drugmanunwrapping matches MATLAB when no random draw is needed", {
  for (case in fx_cases("unwrap")) {
    f <- fx_load("unwrap", case)
    if (f$fn != "ok" || length(f$u) > 1 || (length(f$u) == 1 && is.finite(f$u))) next
    expect_parity(cvp_drugmanunwrapping(as.vector(f$x), f$Nfft), as.vector(f$ph), label = case)
  }
})

test_that("drugmanunwrapping reports the Nfft correction and uses R's generator without recorded draws", {
  x <- sin(1:64)
  expect_message(cvp_drugmanunwrapping(x, 65), "corrected")
  set.seed(1); a <- cvp_drugmanunwrapping(c(1, 3, 5, 1)); set.seed(1); b <- cvp_drugmanunwrapping(c(1, 3, 5, 1))
  expect_identical(a, b)
})
