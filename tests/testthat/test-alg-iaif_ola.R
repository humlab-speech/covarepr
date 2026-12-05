test_that("iaif_ola matches MATLAB", {
  for_cases("iaif_ola", function(x, fs, f) {
    r <- if (f$kind == 0) cvp_iaif_ola(x, fs) else cvp_iaif_ola(x, fs, f$winLen, f$winShift)
    for (k in c("g", "gd", "a", "ag")) expect_bound(as.vector(r[[k]]), as.vector(f[[k]]), paste0("ola_", k), f$case)
  })
})
