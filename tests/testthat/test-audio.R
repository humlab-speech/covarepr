ids <- c("a1", "a32b", "a64b", "addf8", "arctic_a0007", "arctic_bdl1", "cresc", "glottalized",
         "syn_pulse", "syn_vowel", "syn_noise", "syn_silence", "syn_short", "syn_dc", "syn_clipped")
test_that("canonical audio fixtures are present", {
  skip_if_cran_subset()
  expect_setequal(fx_cases("audio"), ids)
  expect_equal(fx_load("audio", "a1")$fs, 44100)
  expect_equal(fx_load("audio", "addf8")$fs, 8000)
  expect_true(all(fx_load("audio", "syn_silence")$x == 0))
  for (id in ids) expect_null(dim(fx_load("audio", id)$x))
})
test_that("fixtures stay small enough to commit", {
  files <- list.files(fx_root(), recursive = TRUE, full.names = TRUE)
  expect_lt(sum(file.size(files)), 50e6)
})
