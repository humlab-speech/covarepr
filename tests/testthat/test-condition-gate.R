test_that("condition gate uses the sensitivity bound below the cap", {
  e <- c(1, 1, 1)
  a <- e + c(0, 1e-3, 0)
  # 100*s = 5e-3 (below the 1e-2 cap): allowed = peak*(1e-8 + 5e-3)
  expect_null(condition_gate_problem(a, e, "res", "gated", sens = c(0, 5e-5, 0)))
  expect_match(condition_gate_problem(a, e, "res", "gated", sens = c(0, 1e-6, 0)), "outside")
})

test_that("condition gate is structural when sensitivity exceeds the cap", {
  e <- c(1, 1)
  a <- c(1, 2)
  expect_null(condition_gate_problem(a, e, "res", "ill", sens = c(0, 1)))
  expect_match(condition_gate_problem(c(1, NA), e, "res", "ill", sens = c(0, 1)), "NaN")
  expect_match(condition_gate_problem(c(1, 2, 3), c(1, 1), "res", "ill", sens = c(0, 1)), "shape")
})

test_that("frame sensitivity maps to the frame samples and rounds like MATLAB", {
  # two frames of 3 samples, shift 2; the second frame starts at sample 3
  s <- gate_expand_frames(c(0.25, 0.75), n = 5, frame_len = 3, shift = 2)
  expect_equal(s, c(0.25, 0.25, 0.75, 0.75, 0.75))
  expect_equal(gate_round(2.5), 3)
  expect_equal(gate_round(1.5), 2)
})
