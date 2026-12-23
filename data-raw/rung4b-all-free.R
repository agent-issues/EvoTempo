# Rung 4b under the mean-rate model with every parameter free: the augmented
# sampler against MCMC on the exact product-space likelihood (#4)
# Pre-registered in dev/plans/rung4-remaining.md.  From the package root, with
# EvoTempo installed:
#   Rscript data-raw/rung4b-all-free.R [nCore]
# Finished chains are kept in rung4b-all-free/pieces/, so that a run that is
# stopped goes on from there.
library("EvoTempo")
library("parallel")

nCore <- as.integer(c(commandArgs(trailingOnly = TRUE), "2")[[1]])
outDir <- "data-raw/rung4b-all-free"
pieceDir <- file.path(outDir, "pieces")
dir.create(pieceDir, recursive = TRUE, showWarnings = FALSE)
fixture <- readRDS("data-raw/rung5-results/rung4b.rds")
model <- DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.5)
priors <- c(TempoPriors(), rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))

Chain <- function(seed) {
  set.seed(seed)
  samples <- if (seed < 54000) {
    TempoMCMC(
      fixture$tt, model, fixture$truth, priors, nIter = 20000, burnin = 1000, nSlice = 20,
      moves = c(tree = 1, node = 2, tip = 2, branch = 2, joint = 1),
      characters = matrix(fixture$character), minAcceptance = 0
    )$samples
  } else {
    MarginalMCMC(
      fixture$tt, model, fixture$truth, priors, nIter = 8000, burnin = 1000, character = fixture$character
    )
  }
  as.matrix(samples[names(priors)])
}

jobs <- c(53000 + 1:32, 54000 + 1:32)
cl <- makeCluster(nCore)
invisible(clusterEvalQ(cl, library("EvoTempo")))
clusterExport(cl, c("fixture", "model", "priors", "Chain", "pieceDir"))
pieces <- clusterApplyLB(cl, jobs, function(seed) {
  f <- file.path(pieceDir, paste0(seed, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  x <- Chain(seed)
  saveRDS(x, paste0(f, ".tmp"))
  file.rename(paste0(f, ".tmp"), f)
  x
})
stopCluster(cl)

# Per chain, the share of samples at or below the quantiles of the pooled
# marginal chains
probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
marginal <- jobs > 54000
quantiles <- apply(do.call(rbind, pieces[marginal]), 2, stats::quantile, probs)
Below <- function(x) vapply(names(priors), function(p) rowMeans(outer(quantiles[, p], x[, p], `>=`)), probs)
shares <- vapply(pieces, function(x) as.vector(Below(x)), double(length(quantiles)))
SE <- function(x) apply(x, 1, stats::sd) / sqrt(ncol(x))
result <- data.frame(
  parameter = rep(names(priors), each = length(probs)), prob = probs, quantile = as.vector(quantiles),
  marginal = rowMeans(shares[, marginal]), seMarginal = SE(shares[, marginal]),
  augmented = rowMeans(shares[, !marginal]), seAugmented = SE(shares[, !marginal])
)
se <- sqrt(result$seMarginal^2 + result$seAugmented^2)
result$z <- (result$augmented - result$marginal) / se
result$detectable <- 3.5 * se
rownames(shares) <- paste0(result$parameter, result$prob)
utils::write.csv(result, file.path(outDir, "result.csv"), row.names = FALSE)
utils::write.csv(cbind(seed = jobs, t(shares)), file.path(outDir, "chains.csv"), row.names = FALSE)
print(result, digits = 3, row.names = FALSE)
cat("largest |z| of", nrow(result), "tests:", max(abs(result$z)), "\n")
