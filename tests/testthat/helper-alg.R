# Algorithm fixtures: committed ones, plus the full-length set if it was generated locally
alg_roots <- function() {
  roots <- c(fx_root(), file.path(dirname(fx_root()), "fixtures-local"),
             file.path(dirname(fx_root()), "fixtures-local", "svd_parity"))  # SVD excerpts, tools/matlab/fx_inputs.m
  roots[dir.exists(roots)]
}
alg_input <- function(root, id) {
  d <- covarepr:::.read_case(file.path(root, "inputs", id))
  if (!is.null(d$x)) return(list(x = d$x, fs = d$fs))  # SVD cases carry their signal
  a <- fx_load("audio", d$source)
  list(x = a$x[d$start + seq_len(d$len)], fs = a$fs)
}
# fun(x, fs, expected); expected$fn == "error" means MATLAB raised an error and so must we
for_cases <- function(group, fun, error = paste0("^", group, ": ")) {
  seen <- 0
  for (root in alg_roots()) {
    for (case in list.files(file.path(root, group))) {
      f <- covarepr:::.read_case(file.path(root, group, case))
      i <- alg_input(root, f$id)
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
}
