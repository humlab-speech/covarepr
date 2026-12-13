# Voice quality family. max|actual - expected| <= bound * max|expected|.
# PROPOSED 2026-12-13, awaiting owner approval (as the 50 kHz bounds were proposed first, then approved).
parity_bounds_vq <- c(
  # cpp: log of a log-spectrum is ill-conditioned. MATLAB itself moves up to 1.1e-8 (absolute, values ~6-11)
  # under 1e-15 relative input noise (tools/matlab/probe_cpp.m); ours differs by at most 9.4e-10 of the peak
  # over 15 inputs x 4 variants (worst syn_dc, smooth variant).
  cpp = 1e-9
)
