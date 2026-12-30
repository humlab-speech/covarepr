# Approved by owner 2026-12-14: env_fihr/env_fihrzp coefficients differ from MATLAB by cos() round-off
# amplified by lpc. max|actual - expected| <= bound * max|expected|; macOS worst measured 2.1e-11 (fihr,
# f0 = 250) and 7.3e-12 (fihrzp, f0 = 130); Linux x86_64/gcc worst 2.15e-11 (fihrzp).
# macOS arm64 since 2026-12-30 (helper-bounds.R): twice the worst measured with CVP_PARITY=full, in brackets.
parity_bounds_envelope <- if (cvp_exact_platform()) {
  c(env_fihr_lp = 3.3e-12,    # [1.6e-12, f250]
    env_fihrzp_lp = 1.1e-11,  # [5.3e-12, f330]
    env_wlp_ste_a = 4.2e-11,  # [2.1e-11, std]
    env_swlp_ste_a = 1.6e-11) # [7.6e-12, m9]
} else c(env_fihr_lp = 5e-11, env_fihrzp_lp = 5e-11,
         env_wlp_ste_a = 5e-11, env_swlp_ste_a = 5e-11)
# Also approved 2026-12-14: env_wlp_ste / env_swlp_ste coefficients (ill-conditioned normal equations; macOS worst
# 2.1e-11 and 7.6e-12 of max|A|; Linux gcc worst 1.17e-11; the weights w are exact to 4e-16).
