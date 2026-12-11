# The default grid (grid = "z") is unchanged by #146: seeded chains with `s`
# free reproduce the values computed on main before the change (fefe089).

xgdPhylo <- structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                    c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4, root.edge = 0.6),
  class = "phylo")
xgdTree <- TempoTree(xgdPhylo, ranges = cbind(c(0.2, 0, 0.5, 0.5, 0),
                                              c(2.5, 0, 3, 3.5, 0)))
xgdPar <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.3, s = 1, rate = 0.4)

XgdRun <- function(engine, model = DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7)) {
  set.seed(146)
  chars <- matrix(sample(0:1, 5 * 3, replace = TRUE), 5)
  priors <- c(TempoPriors()[c("lambda", "theta", "s")],
              rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
  run <- TempoMCMC(xgdTree, model, xgdPar, priors, nIter = 8, burnin = 0,
                   nSlice = 4, characters = chars,
                   moves = c(node = 1, tip = 1, branch = 1, joint = 1, shift = 1,
                             nodeAge = 1, slide = 1),
                   minAcceptance = 0, engine = engine)
  as.vector(as.matrix(run$samples[, c("lambda", "theta", "s", "rate", "logPost")]))
}

test_that("Default-grid chains are those of main before #146", {
  cpp <- XgdRun("cpp")
  ref <- XgdRun("R")
  stop("PROBE cpp=", paste(sprintf("%.17g", cpp), collapse = ","),
       " R=", paste(sprintf("%.17g", ref), collapse = ","))
})
