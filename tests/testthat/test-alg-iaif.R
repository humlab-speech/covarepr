test_that("iaif matches MATLAB", {
  for_cases("iaif", function(x, fs, f) {
    frame <- as.numeric(f$frame)
    r <- cvp_iaif(frame, fs, f$p_vt, f$p_gl, f$d, f$hpfilt, as.numeric(f$given))
    for (k in c("g", "dg", "a", "ag", "hpfilter_out")) expect_parity(as.vector(r[[k]]), as.vector(f[[k]]))
  })
})
