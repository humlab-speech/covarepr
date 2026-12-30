# The rate matrix is the source of truth for the core/full sampling-rate sweep.
rate_matrix <- function() {
  utils::read.csv(testthat::test_path("..", "..", "tools", "parity", "matrix.csv"),
                  stringsAsFactors = FALSE)
}

rate_cases <- function() {
  roots <- unique(c(fx_root(),
                    testthat::test_path("..", "fixtures-local"),
                    testthat::test_path("..", "fixtures-local", "parity"),
                    testthat::test_path("..", "fixtures-local", "svd_parity")))
  roots <- roots[dir.exists(roots)]
  rows <- list()
  for (root in roots) {
    for (group in list.dirs(root, recursive = FALSE, full.names = FALSE)) {
      dir <- file.path(root, group)
      for (case in list.files(dir)) {
        if (!startsWith(case, "rate_")) next
        if (!file.exists(file.path(dir, case, "manifest.json"))) next
        d <- covarepr:::.read_case(file.path(dir, case))
        m <- fx_meta(d)
        if (is.null(m$fs) || !length(m$fs) || !is.finite(as.numeric(m$fs))) next
        rows[[length(rows) + 1]] <- data.frame(
          root = root, group = group, case = case,
          tier = fx_tier_of(d), fs = as.numeric(m$fs), stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(rows)) return(data.frame())
  do.call(rbind, rows)
}

test_that("tier filtering is monotone and defaults to core", {
  expect_true(tier_includes("core", "core"))
  expect_false(tier_includes("full", "core"))
  expect_true(tier_includes("full", "full"))
  expect_true(tier_includes("core", "all"))
  expect_true(tier_includes(NULL, "core"))
  expect_error(tier_includes("core", "nope"), "arg")
})

test_that("the rate matrix has every core case and a declared full case per rate", {
  skip_if_cran_subset()
  # tools/ is .Rbuildignore'd, so the matrix is absent under R CMD check.
  skip_if_not(file.exists(testthat::test_path("..", "..", "tools", "parity", "matrix.csv")),
              "tools/parity/matrix.csv not shipped in built package")
  mat <- rate_matrix()
  cases <- rate_cases()
  expect_gt(nrow(mat), 0)
  expect_gt(nrow(cases), 0)
  expect_identical(anyDuplicated(paste(cases$group, cases$case)), 0L)

  key <- function(group, fs) paste(group, as.numeric(fs), sep = "@")
  observed <- split(cases$tier, key(cases$group, cases$fs))
  expect_true(all(vapply(observed, function(x) length(unique(x)) == 1L, logical(1))))

  core <- mat[mat$tier == "core", ]
  for (i in seq_len(nrow(core))) {
    k <- key(core$group[i], core$fs[i])
    expect_true(k %in% names(observed), info = k)
    expect_identical(unique(unname(observed[[k]])), "core", info = k)
  }

  if (fx_tier() == "all") {
    full <- mat[mat$tier == "full", ]
    for (i in seq_len(nrow(full))) {
      k <- key(full$group[i], full$fs[i])
      expect_true(k %in% names(observed), info = k)
      expect_identical(unique(unname(observed[[k]])), "full", info = k)
    }
  }

  declared <- key(mat$group, mat$fs)
  expect_true(all(key(cases$group, cases$fs) %in% declared))
})

test_that("a local case can read an input from the committed root", {
  skip_if_cran_subset()
  local <- testthat::test_path("..", "fixtures-local", "parity")
  skip_if_not(dir.exists(local), "no local parity fixtures")
  skip_if_not(dir.exists(file.path(fx_root(), "inputs", "rate_speech_96000")),
              "no rate inputs")
  i <- alg_input(local, "rate_speech_96000")
  expect_identical(i$fs, 96000)
  expect_length(i$x, 9600)
})

test_that("core runs exclude the local root and full runs include it", {
  skip_if_cran_subset()
  skip_if_not(dir.exists(testthat::test_path("..", "fixtures-local", "parity")),
              "no local parity fixtures")
  old <- Sys.getenv("CVP_PARITY", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("CVP_PARITY") else Sys.setenv(CVP_PARITY = old), add = TRUE)
  Sys.setenv(CVP_PARITY = "core")
  expect_false(any(grepl("fixtures-local", alg_roots(), fixed = TRUE)))
  Sys.setenv(CVP_PARITY = "full")
  expect_true(any(grepl("fixtures-local", alg_roots(), fixed = TRUE)))
})

test_that("fx_cases and fx_load follow the active tier roots", {
  skip_if_cran_subset()
  skip_if_not(dir.exists(testthat::test_path("..", "fixtures-local", "parity")),
              "no local parity fixtures")
  old <- Sys.getenv("CVP_PARITY", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("CVP_PARITY") else Sys.setenv(CVP_PARITY = old), add = TRUE)
  Sys.setenv(CVP_PARITY = "core")
  core_cases <- fx_cases("pitch_srh")
  expect_false("rate_speech_96000" %in% core_cases)
  Sys.setenv(CVP_PARITY = "all")
  all_cases <- fx_cases("pitch_srh")
  expect_true("rate_speech_96000" %in% all_cases)
  f <- fx_load("pitch_srh", "rate_speech_96000")
  expect_identical(fx_tier_of(f), "full")
})

test_that("every parity bound is referenced by a parity test or helper", {
  files <- list.files(testthat::test_path(), pattern = "^(test|helper)-.*\\.R$", full.names = TRUE)
  txt <- paste(vapply(files, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), ""), collapse = "\n")
  b <- names(all_bounds())
  used <- vapply(b, function(nm) {
    if (grepl(paste0('"', nm, '"'), txt, fixed = TRUE)) return(TRUE)
    # dynamic bound names in the conditioned-bound loops (iaif_g etc. built with paste0)
    for (pre in c("iaif_", "gci_", "ola_")) if (startsWith(nm, pre)) {
      suf <- sub(paste0("^", pre), "", nm)
      if (grepl(paste0('"', suf, '"'), txt, fixed = TRUE)) return(TRUE)
    }
    # env_fihr_lp/env_wlp_ste_a style names built as paste0(g, "_lp"/"_a")
    if (grepl("_lp$", nm) && grepl(paste0('"', sub("_lp$", "", nm), '"'), txt, fixed = TRUE)) return(TRUE)
    if (grepl("_a$", nm) && grepl(paste0('"', sub("_a$", "", nm), '"'), txt, fixed = TRUE)) return(TRUE)
    FALSE
  }, logical(1))
  expect_identical(setdiff(b, b[used]), character(0),
                   info = paste("unused parity bounds:", paste(setdiff(b, b[used]), collapse = ", ")))
})

test_that("every committed fixture group is named by at least one test", {
  skip_if_cran_subset()
  root <- fx_root()
  skip_if_not(dir.exists(root))
  groups <- basename(list.dirs(root, recursive = FALSE))
  files <- list.files(testthat::test_path(), pattern = "^test-.*\\.R$", full.names = TRUE)
  txt <- paste(vapply(files, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), ""), collapse = "\n")
  missing <- groups[!vapply(groups, function(g) grepl(paste0('"', g, '"'), txt, fixed = TRUE), logical(1))]
  expect_identical(missing, character(0),
                   info = paste("fixture groups not named in any test:", paste(missing, collapse = ", ")))
})
