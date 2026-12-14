test_that("PicDetect and NombredePics match MATLAB", {
  for (case in fx_cases("PicDetect")) {
    f <- fx_load("PicDetect", case)
    r <- cvp_picdetect(as.vector(f$s), f$seuil)
    expect_identical(as.vector(r$ind) * 1, as.vector(f$ind), label = paste(case, "ind")); expect_parity(r$val, as.vector(f$val), label = paste(case, "val"))
  }
  for (case in fx_cases("NombredePics")) {
    f <- fx_load("NombredePics", case)
    expect_equal(cvp_nombredepics(as.vector(f$s), f$f0, f$Fe, f$seuil, f$BW), as.vector(f$n), label = case)
  }
})
test_that("decom matches MATLAB", {
  for (case in fx_cases("decom")) {
    f <- fx_load("decom", case)
    r <- cvp_decom(as.vector(f$s), f$fs, if (f$hasf0 == 1) as.vector(f$f0), f$method)
    expect_parity(r$Oq, as.vector(f$Oq), label = paste(case, "Oq")); expect_parity(r$f0, as.vector(f$f0mes), label = paste(case, "f0"))
    expect_equal(r$npicferm, as.vector(f$npicferm), label = paste(case, "npicferm")); expect_equal(r$npicouver, as.vector(f$npicouver), label = paste(case, "npicouver"))
  }
  expect_error(cvp_decom(rnorm(100), 16000, method = "x"), "^decom: ")
})
test_that("oq_egg matches MATLAB", {
  for (case in fx_cases("oq_egg")) {
    f <- fx_load("oq_egg", case)
    r <- suppressWarnings(cvp_oq_egg(as.vector(f$s), f$fs, if (f$hasf0 == 1) as.vector(f$f0), f$method))
    expect_parity(r$Oq, as.vector(f$Oq), label = paste(case, "Oq")); expect_parity(r$f0, as.vector(f$f0mes), label = paste(case, "f0"))
  }
  expect_error(cvp_oq_egg(rnorm(100), 16000, method = "x"), "^oq_egg: ")
})
test_that("frame-wise EGG functions match MATLAB", {
  for (case in fx_cases("decom_sig")) {
    f <- fx_load("decom_sig", case)
    r <- cvp_decom_sig(as.vector(f$s), f$fs, if (f$hasf0s == 1) f$f0s, f$method)
    expect_parity(r$Oq, as.vector(f$Oq), label = paste(case, "Oq")); expect_parity(r$f0, as.vector(f$f0mes), label = paste(case, "f0"))
    expect_equal(r$npicferm, as.vector(f$npicferm)); expect_equal(r$npicouver, as.vector(f$npicouver)); expect_parity(r$atimes, as.vector(f$atimes), label = paste(case, "atimes"))
  }
  for (case in fx_cases("oq_egg_sig")) {
    f <- fx_load("oq_egg_sig", case)
    r <- suppressWarnings(cvp_oq_egg_sig(as.vector(f$s), f$fs, NULL, f$method))
    expect_parity(r$Oq, as.vector(f$Oq), label = paste(case, "Oq")); expect_parity(r$f0, as.vector(f$f0mes), label = paste(case, "f0")); expect_parity(r$atimes, as.vector(f$atimes), label = paste(case, "atimes"))
  }
})

test_that("peakdet helpers match MATLAB", {
  for (case in fx_cases("smoo")) { f <- fx_load("smoo", case); expect_parity(cvp_smoo(as.vector(f$x), f$C), as.vector(f$r), label = case) }
  for (case in fx_cases("rim")) { f <- fx_load("rim", case); expect_parity(cvp_rim(as.vector(f$d), f$thresh), f$r, label = case) }
  expect_error(cvp_rim(rep(0, 10), 0.5), "^rim: ")
})
test_that("peakdet matches MATLAB", {
  for (case in fx_cases("peakdet")) {
    f <- fx_load("peakdet", case)
    run <- function() cvp_peakdet(as.vector(f$SIG), f$fs, f$F0, f$smoothingstep, f$Method)
    if (f$fn == "error") { expect_error(suppressWarnings(run()), "^(rim|simp|peakdet): ", label = case); next }
    r <- run()
    expect_parity(r$results, f$results, label = paste(case, "results"))
    if (f$Method == 0) { expect_parity(r$SdSIG, as.vector(f$SdSIG), label = paste(case, "SdSIG")); expect_parity(r$dSIG, as.vector(f$dSIG), label = paste(case, "dSIG")) }
  }
})

test_that("trimmer matches MATLAB", {
  for (case in fx_cases("trimmer")) { f <- fx_load("trimmer", case); expect_parity(cvp_trimmer(f$x), f$r, label = case) }
  expect_error(cvp_trimmer(1:3), "^trimmer: ")
})
