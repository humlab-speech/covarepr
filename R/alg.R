# Filter designs outside src/iir_tables.h are computed and may not reproduce MATLAB
.parity_warning <- function(result, fn, fs) {
  if (!result$tabulated)
    warning(fn, ": no tabulated filter design for fs = ", fs, " Hz; parity with MATLAB is not established",
            call. = FALSE)
  result
}

cvp_polarity_reskew <- function(s, fs, use_maxlpresidual = FALSE) {
  .parity_warning(cvp_polarity_reskew_raw(s, fs, use_maxlpresidual), "polarity_reskew", fs)$polarity
}

cvp_gci_sedreams <- function(wave, fs, f0mean, polarity, use_maxlpresidual = FALSE) {
  r <- cvp_gci_sedreams_raw(wave, fs, f0mean, polarity, use_maxlpresidual)
  .parity_warning(r, "gci_sedreams", fs)[c("gci", "MeanBasedSignal", "res")]
}

# MATLAB's round: halves away from zero
.mround <- function(v) sign(v) * floor(abs(v) + 0.5)

cvp_iaif <- function(x, fs, p_vt = 2 * .mround(fs / 2000) + 4, p_gl = 2 * .mround(fs / 4000), d = 0.99,
                     hpfilt = 1, hpfilter_in = numeric(0)) {
  cvp_iaif_raw(x, fs, p_vt, p_gl, d, hpfilt, hpfilter_in)
}

cvp_iaif_gci <- function(x, fs, GCI, p_vt = 2 * .mround(fs / 2000) + 4, p_gl = 2 * .mround(fs / 4000),
                         d = 0.99, hpfilt = 1) {
  cvp_iaif_gci_raw(x, fs, GCI, p_vt, p_gl, d, hpfilt)
}

cvp_iaif_ola <- function(x, fs, winLen = .mround(25 / 1000 * fs), winShift = .mround(5 / 1000 * fs),
                         p_vt = 2 * .mround(fs / 2000) + 4, p_gl = 2 * .mround(fs / 4000), d = 0.99,
                         hpfilt = 1) {
  cvp_iaif_ola_raw(x, fs, winLen, winShift, p_vt, p_gl, d, hpfilt)
}
