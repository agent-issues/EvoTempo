# Rung 4a: time in each tempo bin on each branch, augmented sampler against
# importance-weighted FFBS maps at fixed parameters (#4)
# Pre-registered in dev/plans/rung4-remaining.md.  From the package root, with
# EvoTempo installed:
#   Rscript data-raw/rung4a-branch-bins.R [nCore]
# Finished pieces are kept in rung4a-branch-bins/pieces/, so that a run that is
# stopped goes on from there.
library("EvoTempo")
library("parallel")

nCore <- as.integer(c(commandArgs(trailingOnly = TRUE), "2")[[1]])
outDir <- "data-raw/rung4a-branch-bins"
pieceDir <- file.path(outDir, "pieces")
dir.create(pieceDir, recursive = TRUE, showWarnings = FALSE)
fixture <- readRDS("data-raw/rung4-results/rung4a-rerun-fixture.rds")
model <- DCETModel(rho = 0.5)

# Every path summary also passes the share of each branch spent in each bin
# (branches in rows) to Record()
Prepare <- function() {
  ns <- asNamespace("EvoTempo")
  PathSummary <- ns$.PathSummary
  WithShares <- function(tree, st, pathNodes = ns$.PathNodes(tree)) {
    nBin <- length(st$set$grid$x)
    share <- vapply(pathNodes, function(v) {
      int <- ns$.Intervals(st$paths[[v]], ns$.TopAge(tree, v), tree$age[[v]])
      time <- numeric(nBin)
      for (i in seq_along(int$bin)) time[int$bin[[i]]] <- time[int$bin[[i]]] + int$hi[[i]] - int$lo[[i]]
      time / sum(time)
    }, double(nBin))
    Record(t(share))
    PathSummary(tree, st, pathNodes)
  }
  utils::assignInNamespace(".PathSummary", WithShares, ns = "EvoTempo")
}

Chain <- function(seed, nIter = 50000) {
  set.seed(seed)
  total <- 0
  Record <<- function(share) total <<- total + share
  TempoMCMC(
    fixture$tt, model, fixture$truth, list(), nIter = nIter, burnin = 100, nSlice = 20,
    moves = c(node = 2, tip = 2, branch = 2)
  )
  total / nIter
}

# Sums over draws of w, wx, w^2, w^2 x and w^2 x^2, for weights w / exp(top)
Maps <- function(seed, n = 16000) {
  set.seed(seed)
  shares <- vector("list", n)
  i <- 0
  Record <<- function(share) {
    i <<- i + 1
    shares[[i]] <<- share
  }
  logWeight <- SampleTempoPaths(fixture$tt, fixture$truth, model, n = n, nSlice = 20)$logWeight
  top <- max(logWeight)
  w <- exp(logWeight - top)
  x <- vapply(shares, as.vector, double(length(shares[[1]])))
  list(top = top, w = sum(w), wx = x %*% w, w2 = sum(w^2), w2x = x %*% w^2, w2x2 = x^2 %*% w^2)
}

jobs <- c(44000 + 1:32, 45000 + 1:16)
cl <- makeCluster(nCore)
invisible(clusterEvalQ(cl, library("EvoTempo")))
clusterExport(cl, c("fixture", "model", "Prepare", "Chain", "Maps", "pieceDir"))
invisible(clusterEvalQ(cl, Prepare()))
pieces <- clusterApplyLB(cl, jobs, function(seed) {
  f <- file.path(pieceDir, paste0(seed, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  x <- if (seed < 45000) Chain(seed) else Maps(seed)
  saveRDS(x, paste0(f, ".tmp"))
  file.rename(paste0(f, ".tmp"), f)
  x
})
stopCluster(cl)

maps <- pieces[jobs > 45000]
top <- vapply(maps, `[[`, 0, "top")
Pool <- function(part, power) {
  Reduce(`+`, Map(function(m, s) m[[part]] * s^power, maps, exp(top - max(top))))
}
w <- Pool("w", 1)
reference <- as.vector(Pool("wx", 1)) / w
seReference <- sqrt(as.vector(
  Pool("w2x2", 2) - 2 * reference * Pool("w2x", 2) + reference^2 * Pool("w2", 2)
)) / w
chains <- vapply(pieces[jobs < 45000], as.vector, double(length(reference)))
dims <- dim(pieces[[1]])
result <- data.frame(
  branch = rep(seq_len(dims[[1]]), dims[[2]]), bin = rep(seq_len(dims[[2]]), each = dims[[1]]),
  reference, seReference, chain = rowMeans(chains), seChain = apply(chains, 1, stats::sd) / sqrt(ncol(chains))
)
result$z <- (result$chain - result$reference) / sqrt(result$seChain^2 + result$seReference^2)
result$tested <- result$reference >= 0.01
utils::write.csv(result, file.path(outDir, "result.csv"), row.names = FALSE)
utils::write.csv(
  cbind(seed = jobs[jobs < 45000], t(chains[result$tested, ])),
  file.path(outDir, "chains.csv"), row.names = FALSE
)
tested <- result[result$tested, ]
print(tested[order(-abs(tested$z)), ][1:8, ], digits = 3, row.names = FALSE)
cat("importance ESS of the maps:", w^2 / Pool("w2", 2), "\n")
cat("largest |z| of", nrow(tested), "tests:", max(abs(tested$z)), "\n")
