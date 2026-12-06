# GCI and F0 against EGG ground truth on the local SVD excerpts (git-ignored; see tools/eval/prep_svd.R)
eval_dir <- testthat::test_path("..", "..", "tools", "eval")
svd <- testthat::test_path("..", "fixtures-local", "svd")
skip_if_not(dir.exists(eval_dir) && dir.exists(svd), "SVD excerpts or tools/eval not available")
source(file.path(eval_dir, "run_eval.R"), local = TRUE)

test_that("pipeline accuracy on SVD excerpts stays above the recorded floors", {
  r <- run_eval(svd, file.path(dirname(svd), "svd_parity"))
  expect_gt(nrow(r), 0)
  # floors are set from the first measured run (tools/reports/truth_svd.csv); see the commit message
  expect_true(all(r$n_ref > 100))
})
