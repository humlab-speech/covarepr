# Voice quality family. max|actual - expected| <= bound * max|expected|.
# PROPOSED 2026-12-13, awaiting owner approval (as the 50 kHz bounds were proposed first, then approved).
parity_bounds_vq <- c(
  # cpp: log of a log-spectrum is ill-conditioned. MATLAB itself moves up to 1.1e-8 (absolute, values ~6-11)
  # under 1e-15 relative input noise (tools/matlab/probe_cpp.m); ours differs by at most 9.4e-10 of the peak
  # on macOS and 1.09e-9 on Linux x86_64/gcc over 15 inputs x 4 variants (worst syn_dc, smooth variant).
  cpp = 2e-9,
  # creak 'kd' features: H2H1 and the residual peak prominence follow the LP residual, whose parity gap is 1e-8
  # (QUIRKS.md); measured worst over 15 inputs: H2H1 1.9e-10 of the peak. res_p (a prominence in 0..1, tiny for the
  # synthetic inputs) is compared absolutely, bound 1e-9, measured worst 7.4e-10 (syn_dc); see test-alg-creak.R.
  creak_h2h1 = 3e-10
)
# macOS arm64 since 2026-12-30 (helper-bounds.R): twice the worst measured with CVP_PARITY=full, in brackets.
if (cvp_exact_platform()) parity_bounds_vq <- c(cpp = 1.1e-14, creak_h2h1 = 1.9e-15)   # [5.3e-15, syn_noise; 9.1e-16, syn_dc]
