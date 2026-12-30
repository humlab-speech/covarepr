# Voice activity family. max|actual - expected| <= bound * max|expected| (rows of the feature matrix), or absolute for
# the network outputs. PROPOSED 2026-12-13, awaiting owner approval. Worst measured over 12 inputs, in brackets.
# Causes: LPC error and residual (QUIRKS.md, FFT gap 1e-8) feed lperr, the SRH rows and, through the networks, the outputs;
# cpp is ill-conditioned (see helper-bounds-vq.R).
# macOS arm64 since 2026-12-30 (helper-bounds.R): LPC error, cpp and SRH rows are identical to MATLAB; each bound is
# twice the worst measured with CVP_PARITY=full (12 inputs), 0 where identical. vad_harm keeps 1e-12: it measures
# 5.4e-13 (a1) on the same 12 committed cases, above the earlier annotation [1.8e-13] (made before the backend swap;
# the change is not traced).
parity_bounds_vad <- if (cvp_exact_platform()) c(
  vad_mfcc = 3.3e-14,  # [1.6e-14]
  vad_harm = 1e-12,    # [5.4e-13, a1]
  vad_clarity = 5e-14, # [2.5e-14]
  vad_hps = 0,
  vad_lperr = 8.2e-16, # [4.1e-16]
  vad_cpp = 0,
  vad_srh = 0
) else c(
  vad_mfcc = 1e-11,    # [6.8e-12]
  vad_harm = 1e-12,    # [1.8e-13]
  vad_clarity = 1e-12, # [4.6e-14]
  vad_hps = 1e-13,     # [3.4e-15]
  vad_lperr = 5e-8,    # [2.6e-8]
  vad_cpp = 1e-9,      # [4.4e-10]
  vad_srh = 5e-8       # [2.9e-8]
)
# absolute bounds on the posteriors; MFCC network only sees the MFCC rows, which are exact to 1e-11
vad_post_bounds <- if (cvp_exact_platform()) {
  c(MFCC = 4.8e-15, Sadjadi = 2.6e-13, New = 1.6e-15, Final = 1.3e-13)   # [2.4e-15, 1.3e-13, 7.8e-16, 6.1e-14]
} else c(MFCC = 1e-10, Sadjadi = 5e-7, New = 5e-7, Final = 5e-7)       # [6e-12, 2.9e-7, 6.5e-8, 1.3e-7]
vad_row_output <- function(i) c(rep("vad_mfcc", 13), "vad_harm", "vad_clarity", "vad_lperr", "vad_hps", "vad_cpp", "vad_srh", "vad_srh")[i]
