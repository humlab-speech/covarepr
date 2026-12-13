test_that("every COVAREP .m file has a row in tools/inventory.csv", {
  root <- Sys.getenv("COVAREP_DIR", testthat::test_path("..", "..", "..", "covarep"))
  inv_path <- testthat::test_path("..", "..", "tools", "inventory.csv")
  skip_if_not(dir.exists(root) && file.exists(inv_path), "COVAREP sources or ledger not available")
  inv <- read.csv(inv_path)
  files <- sub("^\\./", "", list.files(root, pattern = "\\.m$", recursive = TRUE))
  expect_setequal(files, inv$file)
  expect_false(any(inv$milestone == "?"))
})
