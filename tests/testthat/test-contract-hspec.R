# Contract and parity tests for cvp_hspec2spec, cvp_hspec2fwcep and cvp_fwcep2hspec (task 12).
test_that("hspec2spec matches MATLAB", {
  for (case in c("hspec2spec_nyq", "hspec2spec_nonyq", "hspec2spec_one")) {
    f <- fx_load("hspec", case)
    r <- cvp_hspec2spec(f$hS, as.logical(f$has_nyquist))
    expect_true(is.complex(r))
    expect_identical(dim(r), dim(matrix(f$r, nrow = if (is.null(dim(f$r))) 1 else nrow(f$r))))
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

test_that("hspec helpers reject bad arguments naming the function", {
  H <- matrix(complex(real = 1, imaginary = 0.5), 2, 9)
  expect_error(cvp_hspec2spec(Re(H)), "hspec2spec: hS must be a complex")
  expect_error(cvp_hspec2spec(H, NA), "hspec2spec: has_nyquist")
  expect_error(cvp_hspec2spec(H[, 1, drop = FALSE]), "hspec2spec")
  C <- t(H)
  expect_error(cvp_hspec2fwcep(Re(C), 16000, 4), "hspec2fwcep: C must be a complex")
  expect_error(cvp_hspec2fwcep(C, 0, 4), "hspec2fwcep: fs must be a positive number")
  expect_error(cvp_hspec2fwcep(C, 16000, 2.5), "hspec2fwcep: order must be a whole number")
  expect_error(cvp_hspec2fwcep(C, 16000, -1), "hspec2fwcep: order")
  expect_error(cvp_hspec2fwcep(C, 16000, 99), "hspec2fwcep: order")
  expect_error(cvp_fwcep2hspec("a", 16000, 64), "fwcep2hspec: fwcep must be a numeric vector")
  expect_error(cvp_fwcep2hspec(1:4, -1, 64), "fwcep2hspec: fs must be a positive number")
  expect_error(cvp_fwcep2hspec(1:4, 16000, 63), "fwcep2hspec: dftlen must be an even")
  expect_error(cvp_fwcep2hspec(1:4, 16000, 2.5), "fwcep2hspec: dftlen must be")
})

test_that("mcep_te output is the hspec2fwcep of the conjugated envelope", {
  f <- fx_load("mcep_te", "std")
  frames <- lapply(seq_len(nrow(f$S)), function(i) list(S = as.complex(f$S[i, ]), f0 = as.numeric(f$f0[i])))
  r <- cvp_mcep_te(frames, f$fs, f$order)
  expect_identical(r$mcep, t(cvp_hspec2fwcep(t(Conj(r$E)), f$fs, f$order)))
  expect_parity(r$mcep, f$mcep, label = "mcep_te mcep")
})
