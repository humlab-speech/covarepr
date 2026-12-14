test_that("modified_group_delay_feature matches MATLAB", {
  for_cases("mgd", function(x, fs, f) {
    r <- cvp_modified_group_delay_feature(x, fs, f$rho, f$gamma, f$ncoef, f$shift)
    expect_parity(r$ts, f$ts, label = paste(f$case, "ts"))
    expect_parity(r$grp_phase[, seq(1, ncol(r$grp_phase), by = 11), drop = FALSE], f$grp_phase, label = paste(f$case, "grp_phase"))
    expect_parity(r$cep, f$cep, label = paste(f$case, "cep"))
  }, error = "^modified_group_delay_feature: ")
})
