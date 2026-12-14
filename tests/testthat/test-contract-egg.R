# Contract and edge tests for the EGG helpers (M7). These use in-memory synthetic
# waveforms and do not need MATLAB fixtures.
egg_frame <- function() {
  e <- contract_egg_wave(fs = 16000, dur = 0.15, f0 = 125, oq = 0.6, noise = 0.005)
  list(e = e, de = c(0, diff(e)))
}

test_that("PicDetect and NombredePics reject malformed inputs and handle short signals", {
  fr <- egg_frame()
  p <- cvp_picdetect(fr$de, 0.5)
  expect_true(length(p$ind) >= 1)
  expect_identical(length(p$val), length(p$ind))
  expect_true(all(fr$de[p$ind] == p$val))

  # seuil <= 1 is a relative threshold; seuil > 1 is a period in samples.
  p2 <- cvp_picdetect(fr$e, 128)
  expect_true(length(p2$ind) >= 1)
  expect_true(all(diff(p2$ind) > 0))
  expect_identical(cvp_picdetect(numeric(2), 0.5), list(val = numeric(0), ind = integer(0)))

  expect_true(is.numeric(cvp_nombredepics(pmax(fr$de, 0), 125, 16000, 0.5, 40)))
  contract_expect_error(cvp_picdetect("not a signal", 0.5), "PicDetect")
  contract_expect_error(cvp_picdetect(fr$de, "x"), "PicDetect")
  contract_expect_error(cvp_nombredepics(pmax(fr$de, 0), 0, 16000, 0.5, 40), "NombredePics")
  contract_expect_error(cvp_nombredepics(pmax(fr$de, 0), 125, 0, 0.5, 40), "NombredePics")
})

test_that("smoo, rim, cro and trimmer have defined edge behaviour", {
  d <- c(0, 0, 1, 3, 1, 0, 0, -1, -3, -1, 0, 0, 2, 5, 2, 0, 0)
  expect_length(cvp_smoo(d, 2), length(d))
  expect_true(all(is.finite(cvp_smoo(d, 1))))
  contract_expect_error(cvp_smoo(d, 0), "smoo")
  contract_expect_error(cvp_smoo(d, -1), "smoo")
  contract_expect_error(cvp_smoo("x", 1), "smoo")

  r <- cvp_rim(d, 0.5)
  expect_true(is.matrix(r) && ncol(r) == 2)
  expect_true(all(r[, 1] >= 1 & r[, 2] > r[, 1]))
  contract_expect_error(cvp_rim(rep(0, 10), 0.5), "rim")
  contract_expect_error(cvp_rim(d, "x"), "rim")

  coef <- c(16000, 1, 1, 0)
  cr <- cvp_cro(d, coef)
  expect_true(is.matrix(cr) && ncol(cr) == 2)
  contract_expect_error(cvp_cro(d, c(16000, 1, 1)), "CRO")

  sheet <- matrix(c(1, 2, 3, 1, 2, 3, 1, 4, 5), nrow = 3, byrow = TRUE)
  t <- cvp_trimmer(sheet)
  expect_identical(t[3, ], c(0, 0, 0))
  contract_expect_error(cvp_trimmer(1:3), "trimmer")
  contract_expect_error(cvp_trimmer("x"), "trimmer")
})

test_that("ampos, detectmult and simp handle single and multiple closing peaks", {
  d <- c(0, 0, 1, 3, 1, 0, 0, -1, -3, -1, 0, 0, 2, 5, 2, 0, 0)
  rims <- cvp_rim(d, 0.1)
  am <- cvp_ampos(d, rims, 1, 1 / 16000, 0, 0.25)
  expect_true(is.matrix(am$TGEI) && ncol(am$TGEI) == 3)
  expect_length(am$valid, nrow(am$TGEI))
  expect_true(all(am$TGEI[, 3] >= 0))
  empty <- cvp_ampos(d, NULL, 1, 1 / 16000, 0, 0.25)
  expect_identical(dim(empty$TGEI), c(0L, 3L))

  dp <- cvp_detectmult(am$TGEI, 500)
  expect_length(dp, nrow(am$TGEI))
  expect_true(all(dp %in% 0:3))
  for (method in 0:3) {
    sp <- cvp_simp(am$TGEI, dp, method)
    expect_true(is.matrix(sp$simppeak) && ncol(sp$simppeak) == 2)
  }
  # Method 4 without a previous selection must fail rather than silently reuse state.
  close <- matrix(c(1, 0.5, 0.00625, 2, 0.4, 0.00630), nrow = 2, byrow = TRUE)
  expect_identical(cvp_detectmult(close, 500), c(1, 3))
  contract_expect_error(cvp_simp(close, c(1, 3), 4), "simp")
  contract_expect_error(cvp_simp(close, c(1, 9), 0), "simp")
})

test_that("decom, oq_egg and signal-level wrappers satisfy basic contracts", {
  fr <- egg_frame()
  frame_de <- fr$de[1:320]
  frame_e <- fr$e[1:320]
  for (method in c("max", "first", "last")) {
    r <- cvp_decom(frame_de, 16000, 125, method)
    expect_named(r, c("Oq", "f0", "npicferm", "npicouver"))
    expect_true(is.finite(r$Oq) && r$Oq >= 0 && r$Oq <= 1)
    expect_true(is.finite(r$f0))
  }
  for (method in c("35", "50", "howard")) {
    suppressWarnings(r <- cvp_oq_egg(frame_e, 16000, 125, method))
    expect_true(is.finite(r$Oq) && r$Oq >= 0 && r$Oq <= 1)
    expect_true(is.finite(r$f0))
  }
  contract_expect_error(cvp_decom(frame_de, 16000, method = "bad"), "decom")
  contract_expect_error(cvp_oq_egg(frame_e, 16000, method = "bad"), "oq_egg")
  expect_error(cvp_decom(frame_de, 16000, "s"))

  ds <- cvp_decom_sig(fr$de, 16000)
  expect_named(ds, c("Oq", "f0", "npicferm", "npicouver", "atimes"))
  expect_true(all(diff(ds$atimes) > 0))
  os <- cvp_oq_egg_sig(fr$e, 16000, NULL, "35")
  expect_named(os, c("Oq", "f0", "atimes"))
  expect_length(os$atimes, length(os$Oq))
})

test_that("peakdet and its direct helper contracts are exercised", {
  fr <- egg_frame()
  r <- cvp_peakdet(fr$e, 16000, 500, 1, 0)
  expect_true(is.matrix(r$results) || length(r$results) == 0)
  if (length(r$results)) expect_identical(ncol(r$results), 9L)
  expect_length(r$dSIG, length(fr$e) - 1)
  expect_length(r$SdSIG, length(fr$e) - 1)
  for (method in 0:3) {
    expect_silent(cvp_peakdet(fr$e, 16000, 500, 1, method))
  }
  contract_expect_error(cvp_peakdet(fr$e[1:3], 16000, 500, 1, 0), "peakdet")
  contract_expect_error(cvp_peakdet(fr$e, 16000, 500, -1, 0), "peakdet")
  contract_expect_error(cvp_peakdet("x", 16000, 500, 1, 0), "peakdet")
})
