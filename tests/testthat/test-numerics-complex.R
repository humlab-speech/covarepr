# angle, polar (r*exp(i*t)), sqrt(complex) and erfc must be bit-identical to MATLAB R2025b (edge values plus random).
test_that("complex helpers and erfc are bit-identical to MATLAB", {
  d <- fx_load("numerics", "numerics_complex")
  z <- d$arg_z
  got <- covarepr:::cvp_cx_raw("arg", Re(z), Im(z))
  expect_identical(got$re, as.numeric(d$arg_y), label = "arg")
  got <- covarepr:::cvp_cx_raw("polar", as.numeric(d$pol_r), as.numeric(d$pol_t))
  expect_identical(got$re, Re(as.vector(d$pol_y)), label = "polar re")
  expect_identical(got$im, Im(as.vector(d$pol_y)), label = "polar im")
  z <- d$sq_z
  got <- covarepr:::cvp_cx_raw("csqrt", Re(z), Im(z))
  expect_identical(got$re, Re(as.vector(d$sq_y)), label = "csqrt re")
  expect_identical(got$im, Im(as.vector(d$sq_y)), label = "csqrt im")
  expect_identical(covarepr:::cvp_elem_raw("erfc", as.numeric(d$erfc_x), numeric(length(d$erfc_x))),
                   as.numeric(d$erfc_y), label = "erfc")
})
