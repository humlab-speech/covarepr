# The C++ guards behind the R argument checks. The exported functions refuse these inputs first,
# so each is reached through the internal binding; a guard that silently stopped throwing would
# let a bad argument through to Armadillo.
x <- as.numeric(sin(seq_len(400) / 7))
internal <- function(name) getFromNamespace(name, "covarepr")

test_that("algorithm bindings refuse impossible orders and lengths", {
  expect_error(internal("cvp_iaif_raw")(x[1:30], 16000, 10L, 40L, 0.99, 1L, numeric(0)), "LPC order exceeds")
  expect_error(internal("cvp_iaif_ola_raw")(x, 16000, 0L, 80L, 18L, 8L, 0.99, 1L), "winLen >= 1")
  expect_error(internal("cvp_lpcresidual_raw")(x, 0, 80, 18), "need L >= 1")
  expect_error(internal("cvp_maxlpresidual_raw")(x, 0, 18), "need fs > 0")
  expect_error(internal("cvp_pitch_srh_raw")(rep_len(x, 4000), 16000, 50, 0.4, 10), "F0 range must be positive")
})

test_that("primitive bindings refuse malformed input", {
  expect_error(internal("cvp_interp1_real")(1:3, 1:3, 2, "cubic", FALSE, NaN), "unknown method")
  expect_error(internal("cvp_fminbnd_test")("nope", 0, 1, 1e-4, 100L), "unknown test objective")
  expect_error(internal("cvp_ellipord")(1.5, 0.2, 3, 60), "inside \\(0, 1\\)")
  expect_error(internal("cvp_ellipord")(c(0.2, 0.3), c(0.25, 0.35), 3, 60), "band-pass")
  expect_error(internal("cvp_levinson")(c(1, 0.5), 5L), "at least p\\+1")
  expect_error(internal("cvp_kmeans_start")(matrix(1:6 + 0, 3), matrix(numeric(0), 0, 2)), "start centroids")
  expect_error(internal("cvp_firls")(0L, c(0, 1), c(1, 1), 1), "band edge pairs")
  expect_error(internal("cvp_polyfit")(numeric(0), numeric(0), 1L), "non-empty")
})
