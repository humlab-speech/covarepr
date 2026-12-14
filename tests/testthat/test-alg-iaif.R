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
