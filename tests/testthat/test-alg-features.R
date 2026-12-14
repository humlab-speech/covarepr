test_that("COVAREP_formant_extraction matches MATLAB", {
  for (case in fx_cases("COVAREP_formant_extraction")) {
    f <- fx_load("COVAREP_formant_extraction", case)
    r <- suppressWarnings(cvp_covarep_formant_extraction(as.vector(f$x), f$fs, f$sample_rate))
    expect_parity(r$formants, f$formants, label = paste(case, "formants"))
    expect_parity(r$vowelSpace, as.vector(f$vowelSpace), label = paste(case, "vowelSpace"))
  }
  expect_error(cvp_covarep_formant_extraction(numeric(100), 16000), "^COVAREP_formant_extraction: ")
})

test_that("COVAREP_feature_extraction matches MATLAB given the same draws", {
  f <- fx_load("COVAREP_feature_extraction", "std")
  u <- as.vector(f$u); pos <- 0
  rand <- function(n) { r <- u[pos + seq_len(n)]; pos <<- pos + n; r }
  r <- suppressWarnings(covarepr:::.covarep_feature_extraction(as.vector(f$x), f$fs, f$sample_rate, rand))
  expect_equal(dim(r$features), dim(f$features))
  expect_equal(colnames(r$features), covarepr:::.cfe_names)
  expect_equal(pos, length(u))
  nm <- colnames(r$features)
  dd <- grep("^HMPDD_", nm)
  nz <- which(rowSums(abs(f$features[, dd, drop = FALSE])) > 0)
  edge <- c(nz[seq_len(parity_feat_hmpdd_edge_rows)], rev(nz)[seq_len(parity_feat_hmpdd_edge_rows)])
  for (j in seq_len(ncol(f$features))) {
    a <- r$features[, j]; e <- f$features[, j]
    if (nm[j] == "creak") { expect_true(all(a >= 0 & a <= 1)); next }
    if (nm[j] == "Rd") expect_parity(a, e, rel = 0, abs = parity_bound_feat_rd, label = nm[j])
    else if (nm[j] == "Rd_conf") expect_parity(a, e, rel = 0, abs = parity_bound_feat_rdconf, label = nm[j])
    else if (j %in% dd) expect_parity(a[-edge], e[-edge], label = nm[j])
    else expect_parity(a, e, label = nm[j])
  }
})
