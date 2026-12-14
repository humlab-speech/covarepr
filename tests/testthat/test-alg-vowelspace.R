test_that("getVowelSpace matches MATLAB", {
  for (case in fx_cases("vowelspace")) {
    f <- fx_load("vowelspace", case)
    X <- matrix(f$X, ncol = if (case == "threecols") 3 else 2)
    run <- function() cvp_get_vowel_space(X, f$gender, if (f$polygon == 1) "polygon" else "triangle", f$scaling == 1)
    if (f$fn == "error") { expect_error(run(), "^getVowelSpace: ", info = case); next }
    if (case == "few") expect_warning(run(), "More formant observations")
    r <- suppressWarnings(run())
    expect_parity(r$ratio, f$ratio, label = paste(case, "ratio"))
    if (case != "few") expect_parity(r$centroids, matrix(f$centroids, ncol = 2), label = paste(case, "centroids"))
  }
})
test_that("getVowelSpace argument checks", {
  X <- matrix(600, 10, 2)
  expect_error(cvp_get_vowel_space(X, 3), "gender")
  expect_error(cvp_get_vowel_space(X[, 1, drop = FALSE], 1), "at least the first two formants")
  expect_error(cvp_get_vowel_space(X, 1, "bogus"), "mode")
  expect_warning(expect_warning(cvp_get_vowel_space(X), "no gender specified"), "More formant")
})
