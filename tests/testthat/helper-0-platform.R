# TRUE where the vendored FFTW and fdlibm reproduce MATLAB R2025b bit for bit: macOS on arm64 (MATLAB's FFTW
# twiddles equal Apple's __sincos_stret, and firls solves through Apple Accelerate). Linux and Windows are close
# but not exact. The parity bounds and the numerics tests choose their tolerance with this (QUIRKS.md, "Numerics").
# Sourced first (helper-0-*), so the helper-bounds files can use it.
cvp_exact_platform <- function() Sys.info()[["sysname"]] == "Darwin" && R.version$arch == "aarch64"
