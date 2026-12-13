test_that("spectrum helpers match MATLAB", {
  for (case in fx_cases("spec")) {
    f <- fx_load("spec", case)
    switch(f$fn,
      hspec2spec = expect_parity(covarepr:::cvp_hspec2spec_raw(matrix(f$h, nrow = if (is.matrix(f$h)) nrow(f$h) else 1), f$nyq == 1), f$S),
      hspec2fwcep = expect_parity(covarepr:::cvp_hspec2fwcep_raw(as.complex(f$C), f$fs, f$order), f$fwcep, label = case),
      fwcep2hspec = expect_parity(covarepr:::cvp_fwcep2hspec_raw(as.vector(f$fwcep), f$fs, f$dftlen), f$H, label = case),
      fail("unknown fixture"))
  }
})
test_that("VAD_SRH matches MATLAB", {
  for_cases("vad_srh", function(x, fs, f) {
    r <- cvp_vad_srh(x, fs, f$f0min, f$f0max)
    expect_parity(r$SRHVal1, f$SRHVal1, label = paste(f$case, "SRHVal1"))
    expect_parity(r$SRHVal2, f$SRHVal2, label = paste(f$case, "SRHVal2"))
  }, error = "^vad: ")
})
test_that("VAD_MFCC matches MATLAB", {
  for_cases("vad_mfcc", function(x, fs, f) expect_parity(cvp_vad_mfcc(x, fs), f$MFCC, label = f$case), error = "^vad: ")
})
