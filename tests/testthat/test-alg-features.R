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

.pf_cfg <- list(all = list(), subset = list(features = c("f0", "VUV", "NAQ", "peakSlope", "F")),
                window = list(start = 0.1, stop = 0.9, features = c("f0", "VUV", "MDQ", "vowelSpace", "VAD"), gender = 1),
                cep = list(features = c("MCEP", "Rd"), mcep_order = 12), hmpd = list(features = c("HMPDM", "HMPDD"), hmpdm_order = 16, hmpdd_order = 8),
                male = list(features = c("f0", "VUV", "F", "vowelSpace"), gender = 1),
                child = list(features = c("f0", "VUV", "F", "vowelSpace"), gender = 2))
test_that("COVAREP_feature_formant_extraction_perfile matches MATLAB given the same draws", {
  for (case in fx_cases("COVAREP_feature_formant_extraction_perfile")) {
    f <- fx_load("COVAREP_feature_formant_extraction_perfile", case)
    if (case == "f0max") {   # MATLAB returns nothing (missing end), the port errors
      expect_error(cvp_covarep_feature_formant_extraction_perfile(as.vector(f$x), f$fs, list(F0max = 400)), "^COVAREP_feature_formant_extraction_perfile: ")
      next
    }
    u <- as.vector(f$u); pos <- 0
    rand <- function(n) { r <- u[pos + seq_len(n)]; pos <<- pos + n; r }
    r <- suppressWarnings(covarepr:::.covarep_feature_formant_extraction(as.vector(f$x), f$fs, .pf_cfg[[case]], rand))
    nm <- strsplit(f$names, ",")[[1]]
    expect_equal(names(r), nm, label = paste(case, "names"))
    expect_equal(dim(as.matrix(r)), dim(f$values), label = paste(case, "dim"))
    expect_equal(pos, length(u), label = paste(case, "draws"))
    dd <- grep("^HMPDD_", nm)
    nz <- if (length(dd)) which(rowSums(abs(f$values[, dd, drop = FALSE])) > 0) else integer(0)
    edge <- if (length(nz)) c(nz[seq_len(parity_feat_hmpdd_edge_rows)], rev(nz)[seq_len(parity_feat_hmpdd_edge_rows)]) else integer(0)
    for (j in seq_along(nm)) {
      a <- r[[j]]; e <- f$values[, j]
      if (nm[j] == "Rd") expect_parity(a, e, rel = 0, abs = parity_bound_feat_rd, label = paste(case, nm[j]))
      else if (nm[j] == "Rd_conf") expect_parity(a, e, rel = 0, abs = parity_bound_feat_rdconf, label = paste(case, nm[j]))
      else if (j %in% dd && length(edge)) expect_parity(a[-edge], e[-edge], label = paste(case, nm[j]))
      else expect_parity(a, e, label = paste(case, nm[j]))
    }
  }
})
