# Direct MATLAB parity for the private EGG peakdet helpers (group egg_helpers).
test_that("CRO matches MATLAB for manual and automatic thresholds", {
  for (case in fx_cases("egg_helpers")) {
    f <- fx_load("egg_helpers", case)
    if (is.null(f$dSIG)) next
    expect_parity(cvp_cro(f$dSIG, f$COEF), f$rims, label = case)
  }
})

test_that("AMPOS matches MATLAB for resampling, methods and empty rims", {
  for (case in fx_cases("egg_helpers")) {
    f <- fx_load("egg_helpers", case)
    if (is.null(f$SIG)) next
    r <- cvp_ampos(f$SIG, f$rims, f$resampC, f$Ts, f$method, f$propthresh)
    if (case == "ampos_empty") {
      expect_identical(length(r$TGEI), 0L)
      expect_identical(length(r$valid), 0L)
    } else {
      expect_parity(r$TGEI, f$TGEI, label = paste(case, "TGEI"))
      expect_parity(r$valid, f$valid, label = paste(case, "valid"))
    }
  }
})

test_that("detectmult matches MATLAB for double, middle and isolated peaks", {
  for (case in fx_cases("egg_helpers")) {
    f <- fx_load("egg_helpers", case)
    if (is.null(f$doublepeaks) || !is.null(f$method)) next
    expect_parity(cvp_detectmult(f$TGEI, f$maxF), f$doublepeaks, label = case)
  }
})

test_that("simp matches MATLAB for methods 0..3 and refuses method 4 without state", {
  for (case in fx_cases("egg_helpers")) {
    f <- fx_load("egg_helpers", case)
    if (is.null(f$method) || is.null(f$TGEI) || is.null(f$doublepeaks)) next
    if (f$fn == "error") {
      expect_error(cvp_simp(f$TGEI, f$doublepeaks, f$method), "^simp: ", info = case)
    } else {
      r <- cvp_simp(f$TGEI, f$doublepeaks, f$method)
      expect_parity(r$simppeak, f$simppeak, label = paste(case, "simppeak"))
      expect_parity(r$BUND, f$BUND, label = paste(case, "BUND"))
    }
  }
})
