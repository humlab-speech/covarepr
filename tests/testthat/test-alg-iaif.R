test_that("iaif matches MATLAB", {
  for_cases("iaif", function(x, fs, f) {
    frame <- as.numeric(f$frame)
    r <- cvp_iaif(frame, fs, f$p_vt, f$p_gl, f$d, f$hpfilt, as.numeric(f$given))
    for (k in c("g", "dg", "a", "ag")) {
      expect_conditioned_bound(as.vector(r[[k]]), as.vector(f[[k]]), paste0("iaif_", k), f$case, f$sens)
    }
    expect_parity(as.vector(r$hpfilter_out), as.vector(f$hpfilter_out))
  })
})

test_that("IAIF high-pass taps match MATLAB at tabulated rates", {
  for (case in fx_cases("iaif_hpf")) {
    f <- fx_load("iaif_hpf", case)
    r <- cvp_iaif(rep(0.1, 8), f$fs, 1, 1, 0.99, 1)
    expect_identical(as.vector(r$hpfilter_out), as.vector(f$h), label = case)
  }
})
