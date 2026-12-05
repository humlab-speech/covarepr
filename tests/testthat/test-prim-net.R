test_that("network forward pass matches sim()", {
  for (case in fx_cases("net")) {
    f <- fx_load("net", case)
    expect_parity(cvp_net_sim(cvp_net(case), f$X), f$Y)
  }
})
test_that("wrong feature count is an error", {
  expect_error(cvp_net_sim(cvp_net("creak"), matrix(0, 35, 1)), "net_sim: ")
})
