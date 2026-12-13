# Penguin CET pipeline: summarise.R reports rank-normalised split R-hat and bulk
# and tail ESS (MkPrime:::.Rhat, .EssBulk, .EssTail), and charLL rather than
# logPost, on synthetic chains (#94).
#
#   Rscript data-raw/empirical/penguins/cet/check-summarise.R
#
# Four chains of 80 samples on the penguin start tree: `theta` and `charLL` are
# independent draws around one centre in every chain (converged), `lambda` has
# chain means 5 sd apart (not converged), logPost is a function of theta.
# Checks: convergence.csv has columns rhat, essBulk and essTail and no psrf;
# it has no logPost row but a charLL row; R-hat is near 1 for the converged
# parameters and large for lambda; the headline names R-hat and the bulk and
# tail ESS.  Before #94 it had minEss, totalEss and psrf, and logPost.
suppressMessages(library(EvoTempo))
source("data-raw/empirical/penguins/cet/common.R")
rscript <- file.path(R.home("bin"), "Rscript")
fail <- character()
Check <- function(ok, what) {
  cat(sprintf("%s %s\n", if (isTRUE(ok)) "ok  " else "FAIL", what))
  if (!isTRUE(ok)) fail <<- c(fail, what)
}
root <- tempfile("summarise")
tree <- ape::write.tree(ape::read.tree(file.path(cetDir, "data", "start-tree.nwk")))
set.seed(94)
n <- 80
for (k in 1:4) {
  d <- file.path(root, sprintf("b0g0_run%d", k))
  dir.create(d, recursive = TRUE)
  theta <- exp(stats::rnorm(n, log(0.05), 0.3))
  utils::write.csv(data.frame(lambda = stats::rnorm(n, 5 * k, 1), theta = theta,
                              charLL = stats::rnorm(n, -1700, 3),
                              logPost = log(theta) + 0.81 + stats::rnorm(n, sd = 0.01)),
                   file.path(d, "seg0001_samples.csv"), row.names = FALSE)
  writeLines(rep(tree, n), file.path(d, "seg0001_trees.nwk"))
}
res <- suppressWarnings(system2(rscript, c(file.path(cetDir, "summarise.R"), root),
                                stdout = TRUE, stderr = TRUE))
Check(is.null(attr(res, "status")), "summarise.R runs")
conv <- utils::read.csv(file.path(root, "summary", "convergence.csv"))
Check(all(c("rhat", "essBulk", "essTail") %in% names(conv)) &&
        !any(c("psrf", "minEss", "totalEss") %in% names(conv)),
      "convergence.csv: rhat, essBulk, essTail; no psrf, minEss or totalEss")
Check(!"logPost" %in% conv$parameter && "charLL" %in% conv$parameter,
      "convergence.csv: charLL is reported, logPost is not")
Check(conv$rhat[conv$parameter == "theta"] < 1.05 && conv$rhat[conv$parameter == "charLL"] < 1.05,
      "R-hat of the converged parameters is near 1")
Check(conv$rhat[conv$parameter == "lambda"] > 1.5, "R-hat of lambda (chain means 5 sd apart) is large")
Check(conv$essBulk[conv$parameter == "theta"] > 100 && conv$essTail[conv$parameter == "theta"] > 50,
      "bulk and tail ESS of independent draws are of the order of the draws")
Check(any(grepl("min bulk ESS .*min tail ESS .*max R-hat", readLines(file.path(root, "summary", "headline.txt")))),
      "headline.txt reports bulk ESS, tail ESS and R-hat")
unlink(root, recursive = TRUE)
if (length(fail)) stop("check-summarise.R FAILED: ", paste(fail, collapse = "; "))
cat("check-summarise.R: all checks passed\n")
