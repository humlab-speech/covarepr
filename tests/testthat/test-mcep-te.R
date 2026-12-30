test_that("mcep_te keeps frame order across env_te order groups", {
  fs <- 16000
  w <- contract_vowel(fs, 0.2, 120)
  f0s <- matrix(c(seq(0.02, 0.18, by = 0.02), rep(c(110, 140, 170), length.out = 9)), ncol = 2)
  fr <- cvp_sin_analysis(w, fs, f0s, list(fharmonic = TRUE, use_ls = FALSE, dftlen = 4096, frames_keepspec = TRUE))$frames
  r <- cvp_mcep_te(fr, fs, 12)
  expect_gt(length(unique(r$te_order)), 1L)
  expect_identical(dim(r$mcep), c(length(fr), 13L))
  expect_identical(nrow(r$E), length(fr))
  p <- c(5:9, 1:4)
  rp <- cvp_mcep_te(fr[p], fs, 12)
  expect_equal(rp$mcep, r$mcep[p, ], tolerance = 1e-12)
  expect_equal(rp$E, r$E[p, ], tolerance = 1e-12)
  expect_error(cvp_mcep_te(list(list(f0 = 100)), fs), "frames_keepspec")
})

test_that("mcep_te matches the MATLAB hspec2spec/env_te/hspec2fwcep chain", {
  f <- fx_load("mcep_te", "std")
  frames <- lapply(seq_len(nrow(f$S)), function(i) list(S = as.complex(f$S[i, ]), f0 = as.numeric(f$f0[i])))
  r <- cvp_mcep_te(frames, f$fs, f$order)
  expect_identical(as.numeric(r$te_order), as.numeric(f$te_order))
  expect_parity(Re(r$E), Re(f$E), label = "mcep_te E re")
  expect_parity(Im(r$E), Im(f$E), label = "mcep_te E im")
  expect_parity(r$mcep, f$mcep, label = "mcep_te mcep")
})
