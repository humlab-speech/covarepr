# Packaging and documentation invariants that R CMD check enforces.
# The source package is available during devtools::test() and also under
# R CMD check as <pkg>.Rcheck/00_pkg_src/covarepr.

package_source_root <- function() {
  candidates <- c(
    testthat::test_path("..", ".."),
    testthat::test_path("..", "..", "00_pkg_src", "covarepr")
  )
  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "DESCRIPTION")) &&
        dir.exists(file.path(candidate, "R")) &&
        dir.exists(file.path(candidate, "man"))) {
      return(normalizePath(candidate, mustWork = TRUE))
    }
  }
  NULL
}

expect_empty_check <- function(result) {
  if (is.list(result)) {
    expect_true(all(vapply(result, function(x) length(x) == 0L, logical(1))),
                info = paste(capture.output(str(result)), collapse = "\n"))
  } else {
    expect_length(result, 0L)
  }
}

test_that("all code objects, signatures and Rd files pass R's doc checks", {
  root <- package_source_root()
  skip_if(is.null(root), "source package tree not available")
  expect_empty_check(tools::undoc(dir = root))
  expect_empty_check(tools::codoc(dir = root))
  expect_empty_check(tools::checkDocFiles(dir = root))
  expect_empty_check(tools::checkDocStyle(dir = root))
})

test_that("Rd concept and keyword entries are single index terms", {
  root <- package_source_root()
  skip_if(is.null(root), "source package tree not available")
  files <- list.files(file.path(root, "man"), pattern = "\\.Rd$", full.names = TRUE)
  expect_gt(length(files), 0L)
  text <- paste(
    vapply(files, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), ""),
    collapse = "\n"
  )
  tags <- regmatches(text, gregexpr("\\\\(concept|keyword)\\{([^}]*)\\}", text, perl = TRUE))[[1]]
  expect_gt(length(tags), 0L)
  values <- sub("^\\\\(concept|keyword)\\{([^}]*)\\}$", "\\2", tags)
  bad <- values[grepl("[,;]", values)]
  expect_identical(unique(bad), character(),
                   info = paste(unique(bad), collapse = ", "))
})

test_that("top-level files are standard or excluded by .Rbuildignore", {
  root <- package_source_root()
  skip_if(is.null(root), "source package tree not available")
  ignore_path <- file.path(root, ".Rbuildignore")
  skip_if_not(file.exists(ignore_path), ".Rbuildignore is not shipped")
  patterns <- trimws(readLines(ignore_path, warn = FALSE))
  patterns <- patterns[nzchar(patterns) & !startsWith(patterns, "#")]

  entries <- list.files(root, all.files = TRUE, no.. = TRUE)
  entries <- setdiff(entries, c(".git", ".Rbuildignore"))
  standard <- c(
    "DESCRIPTION", "NAMESPACE", "R", "man", "src", "inst", "tests",
    "vignettes", "data", "demo", "exec", "po", "tools", "build",
    "configure", "configure.ac", "cleanup", "LICENSE", "LICENCE",
    "LICENSE.md", "LICENCE.md", "README", "README.md", "README.Rmd",
    "NEWS", "NEWS.md", "NEWS.Rd", "ChangeLog", "CHANGELOG.md",
    "CHANGELOG", "CITATION", "CITATION.cff"
  )
  ignored <- vapply(entries, function(entry) {
    any(vapply(patterns, function(pattern) grepl(pattern, entry, perl = TRUE), logical(1)))
  }, logical(1))
  offenders <- entries[!(entries %in% standard) & !ignored]
  expect_identical(offenders, character(),
                   info = paste(offenders, collapse = ", "))
})

test_that("R and C++ sources are ASCII and shipped fixtures are not executable", {
  root <- package_source_root()
  skip_if(is.null(root), "source package tree not available")

  code_files <- c(
    list.files(file.path(root, "R"), pattern = "\\.[Rr]$", full.names = TRUE),
    list.files(file.path(root, "src"), pattern = "\\.(c|cc|cpp|h|hpp)$", full.names = TRUE)
  )
  expect_gt(length(code_files), 0L)
  bad_code <- code_files[vapply(code_files, function(f) {
    any(grepl("[^\\x01-\\x7F]", readLines(f, warn = FALSE), perl = TRUE))
  }, logical(1))]
  expect_identical(bad_code, character(), info = paste(basename(bad_code), collapse = ", "))

  fixtures <- file.path(root, "tests", "fixtures")
  skip_if_not(dir.exists(fixtures), "fixtures are not available")
  fixture_files <- list.files(fixtures, recursive = TRUE, full.names = TRUE)
  expect_gt(length(fixture_files), 0L)
  expect_true(all(Sys.readlink(fixture_files) == ""))
  modes <- as.integer(file.info(fixture_files)$mode)
  expect_true(all(is.na(modes) | bitwAnd(modes, 73L) == 0L),
              info = paste(basename(fixture_files[which(
                !is.na(modes) & bitwAnd(modes, 73L) != 0L
              )]), collapse = ", "))
})
