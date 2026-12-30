# Approved by owner 2026-12-14: phases of sin_analysis (row 3 of sins), compared modulo 2*pi, absolute in rad.
# Worst measured 5.7e-10 (least squares, quasi-harmonic; phase of small-amplitude harmonics is ill-conditioned).
# macOS arm64 since 2026-12-30 (helper-bounds.R): twice the worst measured with CVP_PARITY=full, in brackets.
parity_bound_sin_phase <- if (cvp_exact_platform()) 8.1e-10 else 1e-9     # [4.0e-10, ls_quasi]
# Approved by owner 2026-12-14: phases of ahm_air_analysis2 (iterated f0 refinement feeds the final adaptive step);
# macOS worst measured 1.41e-9 rad; Linux x86_64/gcc worst 6.15e-9 (R release) and 1.04e-8 (R oldrel).
parity_bound_ahm_phase <- if (cvp_exact_platform()) 2e-9 else 5e-8      # [9.8e-10, final]
