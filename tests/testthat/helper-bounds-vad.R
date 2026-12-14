# Voice activity family. max|actual - expected| <= bound * max|expected| (rows of the feature matrix), or absolute for
# the network outputs. PROPOSED 2026-12-13, awaiting owner approval. Worst measured over 12 inputs, in brackets.
# Causes: LPC error and residual (QUIRKS.md, FFT gap 1e-8) feed lperr, the SRH rows and, through the networks, the outputs;
# cpp is ill-conditioned (see helper-bounds-vq.R).
parity_bounds_vad <- c(
  vad_mfcc = 1e-11,    # [6.8e-12]
  vad_harm = 1e-12,    # [1.8e-13]
  vad_clarity = 1e-12, # [4.6e-14]
  vad_hps = 1e-13,     # [3.4e-15]
  vad_lperr = 5e-8,    # [2.6e-8]
  vad_cpp = 1e-9,      # [4.4e-10]
  vad_srh = 5e-8       # [2.9e-8]
)
# absolute bounds on the posteriors; MFCC network only sees the MFCC rows, which are exact to 1e-11
vad_post_bounds <- c(MFCC = 1e-10, Sadjadi = 5e-7, New = 5e-7, Final = 5e-7)   # [6e-12, 2.9e-7, 6.5e-8, 1.3e-7]
vad_row_output <- function(i) c(rep("vad_mfcc", 13), "vad_harm", "vad_clarity", "vad_lperr", "vad_hps", "vad_cpp", "vad_srh", "vad_srh")[i]
