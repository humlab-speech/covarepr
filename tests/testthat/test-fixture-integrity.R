# Structural checks on the committed fixture corpus (fast: manifests, sizes and gzip ISIZE only).
fixtures_root <- fx_root()
fixture_manifests <- list.files(fixtures_root, pattern = "^manifest.json$", recursive = TRUE, full.names = TRUE)
fixture_case <- function(manifest) dirname(manifest)
fixture_group <- function(manifest) {
  rel <- sub(paste0("^", fixtures_root, "/"), "", dirname(manifest))
  parts <- strsplit(rel, "/", fixed = TRUE)[[1]]
  parts[1]
}

gzip_isize <- function(path) {
  size <- file.info(path)$size
  if (is.na(size) || size < 4) return(NA_real_)
  con <- file(path, "rb")
  on.exit(close(con))
  seek(con, size - 4, origin = "start")
  isz <- readBin(con, "integer", n = 1, size = 4, endian = "little")
  if (is.na(isz)) NA_real_ else if (isz < 0) isz + 2^32 else as.numeric(isz)
}

test_that("every committed fixture manifest is valid and its binary payload matches", {
  expect_gt(length(fixture_manifests), 0L)
  acc <- new.env(); acc$bad <- character()
  add <- function(manifest, why) acc$bad <- c(acc$bad, sprintf("%s: %s", sub(paste0("^", fixtures_root, "/"), "", manifest), why))
  allowed_matlab <- "25.2.0.2998904 (R2025b)"
  for (mf in fixture_manifests) {
    d <- dirname(mf)
    j <- tryCatch(jsonlite::fromJSON(mf, simplifyVector = FALSE), error = function(e) { add(mf, paste("manifest JSON:", conditionMessage(e))); NULL })
    if (is.null(j)) next
    if (!is.character(j$matlab) || length(j$matlab) != 1 || !j$matlab %in% allowed_matlab)
      add(mf, paste("unexpected matlab version", paste(j$matlab, collapse = ",")))
    if (!is.list(j$fields) || !length(j$fields)) { add(mf, "fields missing"); next }
    expected <- "manifest.json"
    for (nm in names(j$fields)) {
      f <- j$fields[[nm]]
      if (!is.list(f) || !is.character(f$type) || length(f$type) != 1) { add(mf, paste(nm, "bad field")); next }
      if (f$type == "char") {
        if (!is.character(f$value) || length(f$value) != 1) add(mf, paste(nm, "char value not scalar"))
        next
      }
      if (!f$type %in% c("real", "complex")) { add(mf, paste(nm, "unknown type", f$type)); next }
      sz <- suppressWarnings(as.integer(unlist(f$size)))
      if (!length(sz) || anyNA(sz) || any(sz < 0)) { add(mf, paste(nm, "bad size")); next }
      nbytes <- prod(sz) * 8
      files <- if (f$type == "real") paste0(nm, ".bin.gz") else c(paste0(nm, ".re.bin.gz"), paste0(nm, ".im.bin.gz"))
      expected <- c(expected, files)
      for (fn in files) {
        p <- file.path(d, fn)
        if (!file.exists(p)) { add(mf, paste("missing", fn)); next }
        isz <- gzip_isize(p)
        if (is.na(isz) || (nbytes < 2^32 && isz != nbytes)) add(mf, sprintf("%s ISIZE %s != %d", fn, isz, nbytes))
      }
    }
    actual <- list.files(d)
    orphans <- setdiff(actual, expected)
    if (length(orphans)) add(mf, paste("orphan files:", paste(orphans, collapse = ",")))
    if (!is.null(j$meta)) {
      if (!is.list(j$meta)) add(mf, "meta is not an object")
      else if (!is.null(j$meta$tier) && !j$meta$tier %in% c("core", "full", "all")) add(mf, paste("bad tier", j$meta$tier))
      else if (!is.null(j$meta$fs) && length(j$meta$fs) == 1 && !is.finite(as.numeric(j$meta$fs)) && !is.nan(as.numeric(j$meta$fs)))
        add(mf, "meta.fs is not finite or NaN")
    }
    # input/audio reference closure (only for cases that have metadata or id fields)
    ref <- c(j$fields$id$value, j$meta$input)
    for (r in unique(ref[is.character(ref) & nzchar(ref)])) {
      if (!dir.exists(file.path(fixtures_root, "inputs", r)) && !dir.exists(file.path(fixtures_root, "audio", r)))
        add(mf, paste("missing input/audio reference", r))
    }
    src <- j$fields$source$value
    if (is.character(src) && length(src) == 1 && nzchar(src) &&
        !dir.exists(file.path(fixtures_root, "audio", src)))
      add(mf, paste("missing audio source", src))
  }
  bad <- acc$bad
  expect_identical(bad, character(0), info = paste(head(bad, 30), collapse = "\n"))
})

test_that("every error fixture records the MATLAB failure context", {
  bad <- character()
  for (mf in fixture_manifests) {
    j <- tryCatch(jsonlite::fromJSON(mf, simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(j)) next
    f <- j$fields
    is_err <- identical(f$fn$value, "error") || isTRUE(unlist(f$failed$value) == 1)
    if (!is_err) next
    msg <- f$message$value
    has_msg <- is.character(msg) && length(msg) == 1 && nzchar(msg)
    has_kind_id <- is.character(f$kind$value) && is.character(f$id$value)
    if (!has_msg && !has_kind_id) bad <- c(bad, sub(paste0("^", fixtures_root, "/"), "", mf))
  }
  expect_identical(bad, character(0), info = paste("error fixtures without message/kind/id:", paste(bad, collapse = ", ")))
})

test_that("every committed fixture group has a reproducible generator", {
  tools <- testthat::test_path("..", "..", "tools")
  skip_if_not(dir.exists(file.path(tools, "matlab")), "tools/ not shipped in built package")
  gen_files <- c(list.files(file.path(tools, "matlab"), pattern = "\\.m$", full.names = TRUE),
                 file.path(tools, "numerics", "make_wrapper_fixtures.R"))
  gen_text <- unlist(lapply(gen_files[file.exists(gen_files)], readLines, warn = FALSE))
  groups <- unique(vapply(fixture_manifests, fixture_group, character(1)))
  missing <- groups[!vapply(groups, function(g) any(grepl(g, gen_text, fixed = TRUE)), logical(1))]
  expect_identical(missing, character(0), info = paste("groups without a generator:", paste(missing, collapse = ", ")))
})

test_that("the CRAN fixture subset is sorted, complete and exists", {
  tools <- testthat::test_path("..", "..", "tools")
  skip_if_not(file.exists(file.path(tools, "cran_fixtures.txt")), "tools/ not shipped in built package")
  keep <- readLines(file.path(tools, "cran_fixtures.txt"))
  keep <- keep[nzchar(keep)]
  expect_identical(keep, sort(keep, method = "radix"))
  expect_true(all(dir.exists(file.path(fixtures_root, keep))), info = "CRAN keep entries that do not exist")
  pins <- readLines(file.path(tools, "cran_pins.txt"))
  pins <- pins[nzchar(pins)]
  expect_true(all(pins %in% keep), info = paste("pins missing from CRAN list:", paste(setdiff(pins, keep), collapse = ", ")))
  # The bit-exact numerics and wrapper release-gate core groups must ship on CRAN.
  num <- sub("/manifest.json$", "", list.files(file.path(fixtures_root, "numerics"),
                                               pattern = "^manifest.json$", recursive = TRUE))
  num <- paste0("numerics/", num)
  expect_true(all(num %in% keep), info = paste("numerics cases missing from CRAN list:", paste(setdiff(num, keep), collapse = ", ")))
  expect_true(all(c("wrapper/a1_win_44k_16", "wrapper/vad_a1_8k") %in% keep))
  total <- sum(vapply(file.path(fixtures_root, keep), function(d) sum(file.size(list.files(d, recursive = TRUE, full.names = TRUE))), numeric(1)))
  expect_lte(total, 5e6)
})
