# GCI and F0 against EGG ground truth on the local SVD excerpts (git-ignored; see tools/eval/prep_svd.R)
eval_dir <- testthat::test_path("..", "..", "tools", "eval")
svd <- testthat::test_path("..", "fixtures-local", "svd")
skip_if_not(dir.exists(eval_dir) && dir.exists(svd), "SVD excerpts or tools/eval not available")
source(file.path(eval_dir, "run_eval.R"), local = TRUE, chdir = TRUE)

test_that("pipeline accuracy on SVD excerpts stays above the recorded floors", {
  r <- run_eval(svd, file.path(dirname(svd), "svd_parity"))
  expect_gt(nrow(r), 0)
  # Floors sit below the first measured run (tools/reports/truth_svd.csv, 2026-12-06): vowels idr >= 0.988,
  # sentences idr >= 0.859. Loose on purpose: they catch regressions, they are not results.
  vowel <- grepl("_a$", r$id)
  expect_true(all(r$n_ref > 100))
  expect_true(all(r$idr[vowel] >= 0.95) && all(r$idr[!vowel] >= 0.80))
  expect_true(all(r$miss <= 0.12) && all(r$fa <= 0.10))
  expect_true(all(r$ida_acc >= 0.65) && all(r$ida_sd_ms <= 0.5))
  expect_true(all(abs(r$lag_ms) < 1))                 # speech-EGG delay is acoustic travel time, ~0.5 ms
  expect_true(all(r$f0_gross <= 0.08) && all(r$vuv_error <= 0.30))
  expect_false(any(r$parity_warning))                 # every rate tabulated (50 kHz since 0.2.1)
})
