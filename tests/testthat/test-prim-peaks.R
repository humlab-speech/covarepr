test_that("peak finders match MATLAB", {
  for (case in fx_cases("peaks")) {
    f <- fx_load("peaks", case)
    if (f$fn == "findpeaks") {
      expect_parity(cvp_findpeaks(f$x), f$k, rel = 0, abs = 0)
    } else {
      r <- cvp_v_findpeaks(f$x, f$quad == 1, f$valleys == 1, f$w)
      expect_parity(r$k, f$k)
      expect_parity(r$v, f$v)
    }
  }
})
test_that("short input: findpeaks errors like MATLAB, v_findpeaks finds nothing", {
  expect_error(cvp_findpeaks(numeric(0)), "findpeaks: ")
  expect_error(cvp_findpeaks(c(1, 2)), "findpeaks: ")
  expect_length(cvp_v_findpeaks(numeric(0))$k, 0)
})
