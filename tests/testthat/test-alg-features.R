test_that("COVAREP_formant_extraction matches MATLAB", {
  for (case in fx_cases("COVAREP_formant_extraction")) {
    f <- fx_load("COVAREP_formant_extraction", case)
    r <- suppressWarnings(cvp_covarep_formant_extraction(as.vector(f$x), f$fs, f$sample_rate))
    expect_parity(r$formants, f$formants, label = paste(case, "formants"))
    expect_parity(r$vowelSpace, as.vector(f$vowelSpace), label = paste(case, "vowelSpace"))
  }
  expect_error(cvp_covarep_formant_extraction(numeric(100), 16000), "^COVAREP_formant_extraction: ")
})
