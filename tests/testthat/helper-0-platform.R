# TRUE where the vendored FFTW and fdlibm are taken to reproduce MATLAB R2025b bit for bit, so the tight parity
# bounds and the exact numerics checks apply: macOS on arm64 (MATLAB's FFTW twiddles equal Apple's __sincos_stret,
# and firls solves through Apple Accelerate), measured on macOS 27.3. Linux and Windows are close but not exact.
# Env CVP_EXACT=1 asks for the tight set on macOS arm64, CVP_EXACT=0 forces the earlier set; unset, the tight set
# applies except on CRAN (testthat's rule: not interactive and NOT_CRAN not "true"), whose macOS versions are
# unmeasured.
# Sourced first (helper-0-*), so the helper-bounds files can use it. QUIRKS.md, "Numerics".
cvp_exact_platform <- function() {
  if (!(Sys.info()[["sysname"]] == "Darwin" && R.version$arch == "aarch64")) return(FALSE)
  e <- Sys.getenv("CVP_EXACT", unset = NA)
  if (!is.na(e)) return(identical(e, "1"))
  interactive() || isTRUE(as.logical(Sys.getenv("NOT_CRAN", "false")))
}
