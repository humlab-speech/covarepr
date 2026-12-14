# Algorithm fixtures: committed core cases, plus tests/fixtures-local when CVP_PARITY=full/all.
alg_roots <- function() {
  roots <- fx_root()
  if (tier_includes("full")) {
    roots <- c(roots, file.path(dirname(fx_root()), "fixtures-local"),
               file.path(dirname(fx_root()), "fixtures-local", "svd_parity"))  # full-length and SVD fixtures
    if (fx_tier() == "all") roots <- c(roots, file.path(dirname(fx_root()), "fixtures-local", "parity"))
  }
  unique(roots[dir.exists(roots)])
}
input_roots <- function(root = NULL) {
  roots <- c(root, fx_root(), file.path(dirname(fx_root()), "fixtures-local"),
             file.path(dirname(fx_root()), "fixtures-local", "parity"),
             file.path(dirname(fx_root()), "fixtures-local", "svd_parity"))
  unique(roots[dir.exists(roots)])
}
alg_cache <- new.env(parent = emptyenv())
alg_input <- function(root, id) {
  key <- paste(root, id, sep = "\r")
  if (exists(key, envir = alg_cache, inherits = FALSE)) return(get(key, envir = alg_cache))
  dir <- NULL
  for (r in input_roots(root)) {
    d <- file.path(r, "inputs", id)
    if (dir.exists(d)) { dir <- d; break }
  }
  if (is.null(dir)) stop("no input fixture ", id, call. = FALSE)
  d <- covarepr:::.read_case(dir)
  out <- if (!is.null(d$x)) list(x = d$x, fs = d$fs) else {  # SVD/rate cases carry their signal
    a <- fx_load("audio", d$source)
    list(x = a$x[d$start + seq_len(d$len)], fs = a$fs)
  }
  assign(key, out, envir = alg_cache)
  out
}
# fun(x, fs, expected); expected$fn == "error" means MATLAB raised an error and so must we
for_cases <- function(group, fun, error = paste0("^", group, ": "), tier = fx_tier()) {
  seen <- 0
  skipped <- 0
  for (root in alg_roots()) {
    dir <- file.path(root, group)
    if (!dir.exists(dir)) next
    for (case in list.files(dir)) {
      f <- covarepr:::.read_case(file.path(dir, case))
      if (!tier_includes(fx_tier_of(f), tier)) { skipped <- skipped + 1; next }
      input_id <- if (!is.null(f$id)) f$id else fx_meta(f)$input
      if (is.null(input_id) || !length(input_id)) stop("case has no input id: ", case, call. = FALSE)
      i <- alg_input(root, input_id)
      f$case <- case
      if (f$fn == "error" || isTRUE(f$failed == 1)) {
        expect_error(fun(i$x, i$fs, f), error, info = case)
      } else {
        fun(i$x, i$fs, f)
      }
      seen <- seen + 1
    }
  }
  if (!seen) fail(paste("no fixtures for group", group))
  invisible(c(seen = seen, skipped = skipped))
}
