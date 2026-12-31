# Contract and parity tests for cvp_hspec2spec, cvp_hspec2fwcep and cvp_fwcep2hspec (task 12).
test_that("hspec2spec matches MATLAB", {
  for (case in c("hspec2spec_nyq", "hspec2spec_nonyq", "hspec2spec_one")) {
    f <- fx_load("hspec", case)
    r <- cvp_hspec2spec(f$hS, as.logical(f$has_nyquist))
    expect_true(is.complex(r))
    hS <- if (is.null(dim(f$hS))) matrix(f$hS, 1) else f$hS
    expect_identical(dim(r), c(nrow(hS), as.integer(2 * ncol(hS) - if (f$has_nyquist == 1) 2 else 1)))
    expect_bound(Re(r), Re(f$r), "hspec2spec", case)
    expect_bound(Im(r), Im(f$r), "hspec2spec", case)
  }
})

test_that("hspec2fwcep matches MATLAB", {
  for (case in c("hspec2fwcep_std", "hspec2fwcep_fs8k", "hspec2fwcep_one")) {
    f <- fx_load("hspec", case)
    r <- cvp_hspec2fwcep(f$C, f$fs, f$order)
    expect_true(is.matrix(r) && is.double(r))
    expect_identical(nrow(r), as.integer(f$order) + 1L)
    expect_bound(r, f$r, "hspec2fwcep", case)
  }
})

test_that("fwcep2hspec matches MATLAB", {
  for (case in c("fwcep2hspec_std", "fwcep2hspec_d512", "fwcep2hspec_f44k")) {
    f <- fx_load("hspec", case)
    r <- cvp_fwcep2hspec(as.numeric(f$fwcep), f$fs, f$dftlen)
    expect_length(r, f$dftlen / 2 + 1)
    expect_bound(r, as.numeric(f$r), "fwcep2hspec", case)
  }
})

test_that("hspec2spec output shape follows has_nyquist", {
  H <- matrix(complex(real = 1:12, imaginary = 12:1), 3, 4)
  expect_identical(dim(cvp_hspec2spec(H, TRUE)), c(3L, 6L))
  expect_identical(dim(cvp_hspec2spec(H, FALSE)), c(3L, 7L))
  expect_identical(dim(cvp_hspec2spec(H[1, ])), c(1L, 6L))
})

test_that("hspec helpers reject bad arguments naming the function", {
  H <- matrix(complex(real = 1, imaginary = 0.5), 2, 9)
  expect_error(cvp_hspec2spec(Re(H)), "hspec2spec: hS must be a finite complex")
  expect_error(cvp_hspec2spec(H, NA), "hspec2spec: has_nyquist")
  expect_error(cvp_hspec2spec(H[, 1, drop = FALSE]), "hspec2spec: hS needs")
  expect_error(cvp_hspec2spec(H[0, , drop = FALSE]), "hspec2spec: hS needs")
  expect_error(cvp_hspec2spec(H[, 0, drop = FALSE]), "hspec2spec: hS needs")
  expect_error(cvp_hspec2spec(array(1i, c(2, 2, 2))), "hspec2spec: hS must be")
  for (bad in list(NA_complex_, complex(real = Inf, imaginary = 0), complex(real = NaN, imaginary = 0))) {
    Hb <- H; Hb[1, 2] <- bad
    expect_error(cvp_hspec2spec(Hb), "hspec2spec: hS must be a finite")
  }
  C <- t(H)
  expect_error(cvp_hspec2fwcep(Re(C), 16000, 4), "hspec2fwcep: C must be a finite complex")
  expect_error(cvp_hspec2fwcep(C, 0, 4), "hspec2fwcep: fs must be a positive number")
  for (fs in list(NA_real_, Inf, -Inf, NaN, c(8000, 16000)))
    expect_error(cvp_hspec2fwcep(C, fs, 4), "hspec2fwcep: fs must be a positive number")
  expect_error(cvp_hspec2fwcep(C, 16000, 2.5), "hspec2fwcep: order must be a whole number")
  expect_error(cvp_hspec2fwcep(C, 16000, -1), "hspec2fwcep: order")
  expect_error(cvp_hspec2fwcep(C, 16000, 99), "hspec2fwcep: order")
  expect_error(cvp_hspec2fwcep(C[1:2, , drop = FALSE], 16000, 1), "hspec2fwcep: C needs")
  expect_error(cvp_hspec2fwcep(C[, 0, drop = FALSE], 16000, 1), "hspec2fwcep: C needs")
  expect_error(cvp_hspec2fwcep(C[0, , drop = FALSE], 16000, 1), "hspec2fwcep: C needs")
  Cb <- C; Cb[3, 1] <- complex(real = Inf, imaginary = 0)
  expect_error(cvp_hspec2fwcep(Cb, 16000, 4), "hspec2fwcep: C must be a finite")
  expect_identical(dim(cvp_hspec2fwcep(C[, 1], 16000, 4)), c(5L, 1L))   # a vector is one spectrum
  expect_error(cvp_fwcep2hspec("a", 16000, 64), "fwcep2hspec: fwcep must be a finite numeric vector")
  expect_error(cvp_fwcep2hspec(numeric(0), 16000, 64), "fwcep2hspec: fwcep must be")
  expect_error(cvp_fwcep2hspec(c(1, NA), 16000, 64), "fwcep2hspec: fwcep must be")
  expect_error(cvp_fwcep2hspec(c(1, Inf), 16000, 64), "fwcep2hspec: fwcep must be")
  expect_error(cvp_fwcep2hspec(matrix(1, 2, 2), 16000, 64), "fwcep2hspec: fwcep must be")
  expect_error(cvp_fwcep2hspec(1:4, -1, 64), "fwcep2hspec: fs must be a positive number")
  for (fs in list(NA_real_, Inf, NaN)) expect_error(cvp_fwcep2hspec(1:4, fs, 64), "fwcep2hspec: fs must be a positive number")
  expect_error(cvp_fwcep2hspec(1:4, 16000, 63), "fwcep2hspec: dftlen must be an even")
  expect_error(cvp_fwcep2hspec(1:4, 16000, 0), "fwcep2hspec: dftlen must be an even")
  expect_error(cvp_fwcep2hspec(1:4, 16000, 2.5), "fwcep2hspec: dftlen must be")
})

test_that("mcep_te output is unchanged since before the hspec2fwcep refactor (3d6378a)", {
  f <- fx_load("mcep_te", "std")
  frames <- lapply(seq_len(nrow(f$S)), function(i) list(S = as.complex(f$S[i, ]), f0 = as.numeric(f$f0[i])))
  golden <- readRDS(testthat::test_path("golden-mcep-te-3d6378a.rds"))$mcep
  old <- options(covarepr.threads = 1L); on.exit(options(old), add = TRUE)
  r1 <- cvp_mcep_te(frames, f$fs, f$order)
  # Bit-identical where cvp_exact_platform(); on Linux and Windows CI the FFT/libm last bits differ (about 1 ulp per
  # element, relative differences up to ~1e-14 read off the CI logs), so compare to 1e-12 there.
  if (cvp_exact_platform()) expect_identical(unname(r1$mcep), golden) else expect_equal(unname(r1$mcep), golden, tolerance = 1e-12)
  options(covarepr.threads = 4L)
  r4 <- cvp_mcep_te(frames, f$fs, f$order)
  expect_identical(r4$mcep, r1$mcep)
  expect_parity(r4$mcep, f$mcep, label = "mcep_te mcep")
})

test_that("hspec2fwcep is identical on 1 and 4 threads", {
  f <- fx_load("hspec", "hspec2fwcep_std")
  C <- cbind(f$C, f$C * 0.5, Conj(f$C), f$C * 2)
  old <- options(covarepr.threads = 1L); on.exit(options(old), add = TRUE)
  a <- cvp_hspec2fwcep(C, f$fs, f$order)
  options(covarepr.threads = 4L)
  expect_identical(cvp_hspec2fwcep(C, f$fs, f$order), a)
})

test_that("mcep_te propagates NaN per frame instead of aborting the batch", {
  f <- fx_load("mcep_te", "std")
  fr <- function(i) list(S = as.complex(f$S[i, ]), f0 = as.numeric(f$f0[i]))
  normal <- fr(1)
  zero <- list(S = complex(length(normal$S)), f0 = normal$f0)
  nanbin <- normal; nanbin$S[5] <- complex(real = NaN, imaginary = 0)
  single <- cvp_mcep_te(list(normal), f$fs, 24)$mcep
  r <- cvp_mcep_te(list(zero, normal), f$fs, 24)
  expect_identical(dim(r$mcep), c(2L, 25L))
  expect_true(all(is.nan(r$mcep[1, ])))
  expect_identical(r$mcep[2, ], single[1, ])
  r2 <- cvp_mcep_te(list(normal, nanbin), f$fs, 24)
  expect_true(any(is.nan(r2$mcep[2, ])))
  expect_identical(r2$mcep[1, ], single[1, ])
})
