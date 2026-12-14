test_that("iaif_gci matches MATLAB, hostile GCI lists included", {
  for_cases("iaif_gci", error = "^(iaif_gci|gci_sedreams): ", function(x, fs, f) {
    if (f$fn == "error") {  # MATLAB failed while preparing the GCIs, before reaching iaif_gci
      s <- cvp_pitch_srh(x, fs, 50, 500, 10)
      f0 <- ifelse(s$F0s <= 50, 50, s$F0s)
      return(cvp_gci_sedreams(x, fs, cvp_median(f0[f0 > 50 & f0 < 500 & s$VUVDecisions == 1]), 1))
    }
    r <- cvp_iaif_gci(x, fs, as.numeric(f$GCI), f$p_vt, f$p_gl, 0.99, 1)
    samp_sens <- gate_expand_gci(f$sens, fs, as.numeric(f$GCI), length(r$g))
    for (k in c("g", "gd")) {
      expect_conditioned_bound(as.vector(r[[k]]), as.vector(f[[k]]), paste0("gci_", k), f$case, samp_sens)
    }
    for (k in c("a", "ag")) {
      expect_conditioned_bound(r[[k]], f[[k]], paste0("gci_", k), f$case, f$sens)
    }
  })
})
