# Properties that must hold whatever MATLAB does: they do not depend on fixtures.
vowel_x <- local({
  fs <- 16000
  pulses <- as.numeric(seq_len(fs) %% round(fs / 120) == 0)
  r <- exp(-pi * 80 / fs)
  as.numeric(stats::filter(pulses, c(2 * r * cos(2 * pi * 700 / fs), -r^2), method = "recursive"))
})

test_that("results are deterministic", {
  expect_identical(cvp_pitch_srh(vowel_x, 16000, 50, 500), cvp_pitch_srh(vowel_x, 16000, 50, 500))
  expect_identical(cvp_gci_sedreams(vowel_x, 16000, 120, 1), cvp_gci_sedreams(vowel_x, 16000, 120, 1))
  expect_identical(cvp_iaif_gci(vowel_x, 16000, seq(0.1, 0.9, by = 1 / 120)),
                   cvp_iaif_gci(vowel_x, 16000, seq(0.1, 0.9, by = 1 / 120)))
})

test_that("inverting the signal inverts the polarity verdict", {
  p <- cvp_polarity_reskew(vowel_x, 16000)
  expect_true(p %in% c(-1, 1))
  expect_identical(cvp_polarity_reskew(-vowel_x, 16000), -p)
})

test_that("pitch does not depend on polarity or level", {
  a <- cvp_pitch_srh(vowel_x, 16000, 50, 500)
  b <- cvp_pitch_srh(-0.25 * vowel_x, 16000, 50, 500)
  expect_equal(b$F0s, a$F0s); expect_equal(b$VUVDecisions, a$VUVDecisions)
})

test_that("closure instants are in range and distinct (order is not guaranteed, see QUIRKS.md)", {
  gci <- cvp_gci_sedreams(vowel_x, 16000, 120, 1)$gci
  gci <- gci[gci > 0]
  expect_true(all(gci <= length(vowel_x) / 16000))
  expect_false(anyDuplicated(gci) > 0)
})

test_that("SVD excerpts: flipping the speech flips the polarity verdict", {
  svd <- testthat::test_path("..", "fixtures-local", "svd")
  skip_if_not(dir.exists(svd), "no local SVD excerpts")
  for (id in list.files(svd)) {
    s <- covarepr:::.read_case(file.path(svd, id))
    x <- s$x[seq_len(min(length(s$x), 50000))]
    expect_warning(p <- cvp_polarity_reskew(x, s$fs), "parity")   # 50 kHz has no tabulated filters
    expect_warning(q <- cvp_polarity_reskew(-x, s$fs), "parity")
    expect_identical(q, -p, info = id)
  }
})
