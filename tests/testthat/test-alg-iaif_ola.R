test_that("iaif_ola matches MATLAB", {
  for_cases("iaif_ola", function(x, fs, f) {
    r <- if (f$kind == 0) cvp_iaif_ola(x, fs) else cvp_iaif_ola(x, fs, f$winLen, f$winShift)
    samp_sens <- gate_expand_ola(f$sens, length(r$g), gate_round(f$winLen), gate_round(f$winShift))
    for (k in c("g", "gd")) {
      expect_conditioned_bound(as.vector(r[[k]]), as.vector(f[[k]]), paste0("ola_", k), f$case, samp_sens)
    }
    for (k in c("a", "ag")) {
      expect_conditioned_bound(r[[k]], f[[k]], paste0("ola_", k), f$case, f$sens)
    }
  })
})
