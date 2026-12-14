# TreeLikelihood() on long decaying branches (#90).
#
# The tree likelihood integrates D along each branch.  Before #90, D was scaled
# to 1 at the start of a branch and integrated with absolute tolerance atol
# (default 1e-14), so on a branch where D decays far below atol the result was
# wrong, by up to hundreds of nats.  This script compares TreeLikelihood() at
# default tolerances, in both engines, with:
# - FBDTreeLikelihood() (beta = 0, where the two must agree for any tempo
#   generator; spec section 7.2), which #90 also made usable for all-fossil
#   trees with rho = 0;
# - TreeLikelihood() in the C++ engine at atol = 1e-30 (the tight reference
#   of data-raw/empirical/trilobites/cet/check-mkv.R).
#
# Cases:
# - the trilobite start tree (107 fossil tips, ages before 485.4 Ma, rho = 0,
#   condition "survival", start "origin") at the six parameter points of
#   check-mkv.R; case 6 (psi 0.3, 100-Myr stem) is the example of #90;
# - the constructed three-tip tree of tests/testthat/test-TreeLikelihood.R
#   (two fossils on ~300-unit branches), at beta = 0 and beta = 1.
#
# Usage, from the package root, with the version to test first on the library
# path:
#   Rscript data-raw/issue90-long-branch.R [out.csv]
# Results for main (before) and the fix (after) are in
# data-raw/issue90-results/README.md.
setTimeLimit(elapsed = 1800, transient = FALSE)
suppressMessages(library(EvoTempo))
source("data-raw/empirical/trilobites/cet/common.R")
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1]] else "issue90-long-branch.csv"
# FBDTreeLikelihood() returned NaN for rho = 0 before #90
Fbd <- function(...) {
  v <- FBDTreeLikelihood(...)
  if (is.nan(v)) NA_real_ else v
}
Timed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  value <- force(expr)
  c(value, proc.time()[["elapsed"]] - t0)
}

dat <- LoadTrilobites(StartTreeFile(1))
tt <- dat$tree
rootAge <- tt$age[[tt$root]]
grid <- data.frame(lambda = c(3.9, 0.5, 1.0, 0.2, 2.0, 0.1),
                   mu = c(3.87, 0.3, 0.9, 0.05, 1.98, 0.09),
                   psi = c(0.01, 0.05, 0.02, 0.1, 0.005, 0.3),
                   origin = rootAge + c(2.5, 0.5, 5, 20, 50, 100))
rows <- lapply(seq_len(nrow(grid)), function(j) {
  g <- grid[j, ]
  par <- list(lambda = g$lambda, mu = g$mu, psi = g$psi, theta = 0.05, s = 0.6)
  tj <- tt
  tj$stem <- g$origin - rootAge
  model <- CetModel(0, 0)
  cpp <- Timed(TreeLikelihood(tj, par, model, engine = "cpp"))
  r <- Timed(TreeLikelihood(tj, par, model, engine = "R"))
  data.frame(case = sprintf("trilobite-%d", j), beta = 0,
             fbd = Fbd(tj, g$lambda, g$mu, g$psi, 0, condition = "survival",
                       start = "origin"),
             tight = TreeLikelihood(tj, par, model, atol = 1e-30, engine = "cpp"),
             cpp = cpp[[1]], R = r[[1]], secCpp = cpp[[2]], secR = r[[2]])
})

longPhylo <- structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
                             edge.length = c(10, 300, 290, 310),
                             tip.label = c("a", "b", "c"), Nnode = 2,
                             root.edge = 20), class = "phylo")
long <- TempoTree(longPhylo, tipType = c("fossil", "fossil", "extant"))
longPar <- list(lambda = 0.2, mu = 0.15, psi = 0.05, theta = 0.1, s = 0.5)
for (beta in 0:1) {
  model <- DCETModel(nBin = 11, zRange = c(-3, 3), beta = beta, rho = 0.5,
                     condition = "survival", start = "origin")
  cpp <- Timed(TreeLikelihood(long, longPar, model, engine = "cpp"))
  r <- Timed(TreeLikelihood(long, longPar, model, engine = "R"))
  fbd <- if (beta == 0) {
    Fbd(long, 0.2, 0.15, 0.05, 0.5, condition = "survival", start = "origin")
  } else {
    NA_real_
  }
  tight <- TreeLikelihood(long, longPar, model, atol = 1e-40, engine = "cpp")
  rows[[length(rows) + 1L]] <- data.frame(case = "constructed", beta = beta,
                                          fbd = fbd, tight = tight,
                                          cpp = cpp[[1]], R = r[[1]],
                                          secCpp = cpp[[2]], secR = r[[2]])
}
res <- do.call(rbind, rows)
res$cppMinusTight <- res$cpp - res$tight
res$RMinusTight <- res$R - res$tight
res$cppMinusR <- res$cpp - res$R
print(res, digits = 10, row.names = FALSE)
write.csv(res, out, row.names = FALSE)
