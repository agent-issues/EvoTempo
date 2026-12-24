# Seeded TempoMCMC() chains for an identity check across builds (#90).
# TempoMCMC()'s target does not use TreeLikelihood(), so a change to the
# tree-likelihood solver must leave its chains identical().  Run once per build
# and compare:
#   Rscript data-raw/issue90-chain-identity.R <library of main> main.rds
#   Rscript data-raw/issue90-chain-identity.R <library of branch> branch.rds
#   Rscript -e "a <- readRDS('main.rds'); b <- readRDS('branch.rds');
#               sapply(names(a), function(n) {
#                 use <- setdiff(names(a[[n]]), 'checkpoint') # holds closures
#                 identical(a[[n]][use], b[[n]][use]) })"
setTimeLimit(elapsed = 580, transient = FALSE)
args <- commandArgs(TRUE)
lib <- args[[1]]
out <- args[[2]]
.libPaths(c(lib, .libPaths()))
library(EvoTempo, lib.loc = lib)
phy <- structure(list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9), c(9, 4), c(9, 5)),
  edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3), tip.label = c("a", "b", "f", "c", "d"), Nnode = 4,
  root.edge = 0.6), class = "phylo")
tree <- TempoTree(phy, ranges = cbind(c(0.2, 0, 0.5, 0.5, 0), c(2.5, 0, 3, 3.5, 0)))
par <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.3, s = 1, rate = 0.4)
set.seed(4); chars <- matrix(sample(0:1, 5 * 3, replace = TRUE), 5)
priors <- c(TempoPriors()["theta"], rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
res <- list()
for (engine in c("cpp", "R")) for (start in c("root", "origin")) {
  model <- DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7, start = start)
  set.seed(8)
  res[[paste(engine, start)]] <- TempoMCMC(tree, model, par, priors, nIter = 30, nSlice = 4,
    characters = chars, engine = engine)
}
saveRDS(res, out)
cat("done", names(res), "\n")
