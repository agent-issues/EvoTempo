# TreeLikelihood() at default tolerances on the Hymenoptera reference start
# tree, the case of the 2026-11-11 comment on #90: beta = 0, rho 5e-4,
# condition "extant", start "root", against FBDTreeLikelihood().
# Usage, from the package root, with the version to test first on the library
# path: Rscript data-raw/issue90-hymenoptera.R
setTimeLimit(elapsed = 1700, transient = FALSE)
suppressMessages(library(EvoTempo))
source("data-raw/empirical/hymenoptera/cet/common.R")
tt <- LoadHymenoptera()$tree
cat("tips", tt$nTip, "root age", tt$age[[tt$root]], "\n")
model <- DCETModel(beta = 0, gamma = 0, rho = 5e-4, condition = "extant",
                   start = "root")
rates <- rbind(c(0.2, 0.15, 0.05), c(0.5, 0.45, 0.05), c(1, 0.9, 0.01))
for (i in seq_len(nrow(rates))) {
  r <- rates[i, ]
  par <- list(lambda = r[1], mu = r[2], psi = r[3], theta = 1 / 120, s = 0.3)
  fbd <- FBDTreeLikelihood(tt, r[1], r[2], r[3], 5e-4, condition = "extant")
  cat(sprintf("lambda %g mu %g psi %g: FBD %.6f  cpp - FBD %.3g  R - FBD %.3g\n",
              r[1], r[2], r[3], fbd,
              TreeLikelihood(tt, par, model, engine = "cpp") - fbd,
              TreeLikelihood(tt, par, model, engine = "R") - fbd))
}
