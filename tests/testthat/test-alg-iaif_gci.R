test_that("iaif_gci matches MATLAB, hostile GCI lists included", {
  for_cases("iaif_gci", function(x, fs, f) {
    r <- cvp_iaif_gci(x, fs, as.numeric(f$GCI), f$p_vt, f$p_gl, 0.99, 1)
    for (k in c("g", "gd", "a", "ag")) expect_parity(as.vector(r[[k]]), as.vector(f[[k]]))
  })
})
