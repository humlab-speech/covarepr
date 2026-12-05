# Exported COVAREP networks (tools/matlab/export_nets.m). Min/max scaling is the caller's job.
cvp_net <- function(name) {
  dir <- system.file("extdata", "nets", name, package = "covarepr", mustWork = TRUE)
  n <- .read_case(dir)
  list(IW = n$IW, LW = matrix(n$LW, 1), b1 = n$b1, b2 = n$b2, minis = n$minis, maxis = n$maxis)
}

cvp_net_sim <- function(net, X) {
  matrix(cvp_net_sim_arrays(net$IW, net$LW, net$b1, net$b2, as.matrix(X)), 1)
}
