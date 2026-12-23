# Rung 5: imbalance, gamma statistic and branch lengths in tempo units,
# prior-only MCMC against the simulator (#5)
# Pre-registered in dev/plans/rung5-shape.md.  From the package root, with
# EvoTempo installed:
#   Rscript data-raw/rung5-shape.R [nCore]
# Finished pieces are kept in rung5-shape-results/pieces/, so that a run that is
# stopped goes on from there.
library("EvoTempo")
library("parallel")

nCore <- as.integer(c(commandArgs(trailingOnly = TRUE), "2")[[1]])
outDir <- "data-raw/rung5-shape-results"
pieceDir <- file.path(outDir, "pieces")
dir.create(pieceDir, recursive = TRUE, showWarnings = FALSE)

# Model, counts, prior medians and Join() of rung5-validation.R
Sys.setenv(EVOTEMPO_GRID = "default")
lines <- readLines("data-raw/rung5-validation.R")
eval(parse(text = lines[grep("^  suffix <- ", lines):(grep("^  Simulate <- function", lines) - 1)]))
fixed <- as.list(exp(meanlog5))
startTree <- readRDS("data-raw/rung5-results/rung5-K26.rds")$startTree
breaks <- c(0.1, 0.3, 1, 3)

# `lengths`: tempo-scaled length of the branch above each node, by node number
Shape <- function(tree, lengths = NULL) {
  nTip <- tree$nTip
  internal <- tree$postorder
  # Tips below each node: all but sampled ancestors, and the extant ones
  tips <- c(tree$tipType != "ancestor", logical(tree$nNode)) + 0
  extant <- c(tree$tipType == "extant", logical(tree$nNode)) + 0
  colless <- 0
  splits <- numeric(0)
  for (v in internal) {
    kids <- tree$kids[v - nTip, ]
    tips[[v]] <- sum(tips[kids])
    extant[[v]] <- sum(extant[kids])
    if (!tree$sampled[[v - nTip]]) colless <- colless + abs(diff(tips[kids]))
    if (all(extant[kids] > 0)) splits <- c(splits, tree$age[[v]])
  }
  # Pybus & Harvey (2000), on the tree of the extant tips
  splits <- sort(splits, decreasing = TRUE)
  n <- length(splits) + 1
  span <- cumsum(seq(2, n) * (splits - c(splits[-1], 0)))
  total <- span[[n - 1]]
  gamma <- (mean(span[seq_len(n - 2)]) - total / 2) / (total * sqrt(1 / (12 * (n - 2))))

  nodes <- setdiff(EvoTempo:::.PathNodes(tree), tree$root)
  real <- nodes[tree$age[tree$parent[nodes]] > tree$age[nodes]]
  below <- if (is.null(lengths)) {
    rep(NA_real_, length(breaks))
  } else {
    vapply(breaks, function(b) mean(lengths[real] <= b), 0)
  }
  c(colless = colless, gamma = gamma, gammaSquared = gamma^2,
    stats::setNames(below, paste0("lengthBelow", breaks)))
}

Simulated <- function(seed, n) {
  set.seed(seed)
  ns <- asNamespace("EvoTempo")
  set <- ns$.Setup(fixed, model5)
  t(replicate(n, {
    repeat {
      k <- ns$.Sample1(set$prior)
      # More than 5000 branches: cannot meet the counts
      h <- tryCatch(lapply(1:2, function(i) {
        SimulateDCET(
          crown, set$grid$x, set$Q, set$lambda, set$mu, set$psi,
          start = k, rho = model5$rho, maxEdges = 5000
        )
      }), error = function(e) NULL)
      if (is.null(h)) next
      ext <- vapply(h, function(hi) sum(hi$edges$sampled %in% TRUE), 0)
      fos <- vapply(h, function(hi) nrow(hi$fossils), 0)
      if (all(ext > 0) && sum(ext) == nExtant && sum(fos) == nFossil) break
    }
    tree <- ReconstructedTree(Join(h[[1]], h[[2]], set$grid$x[k]), gamma = 1)
    tt <- TempoTree(tree, present = crown)
    lengths <- numeric(tt$nTip + tt$nNode)
    lengths[tree$edge[, 2]] <- attr(tree, "characterLength")
    Shape(tt, lengths)
  }))
}

# The shape statistics as further columns of the samples
Prepare <- function() {
  TreeStats <- asNamespace("EvoTempo")$.TreeStats
  WithShape <- function(tree, lengths = NULL, inverse = NULL) {
    c(TreeStats(tree, lengths, inverse), Shape(tree, lengths))
  }
  utils::assignInNamespace(".TreeStats", WithShape, ns = "EvoTempo")
}

Chain <- function(seed) {
  set.seed(seed)
  tt <- TempoTree(startTree, present = crown)
  tt <- TempoTree(startTree, present = crown, ranges = cbind(0, ifelse(tt$tipType == "extant", 0, crown)))
  run <- TempoMCMC(
    tt, model5, fixed, list(), nIter = 8000, burnin = 200, nSlice = 16,
    moves = c(tree = 1, node = 1, tip = 1, branch = 1, nodeAge = 2, fossilAge = 2, slide = 1, fnpr = 1, saJump = 2),
    minAcceptance = 0
  )
  colMeans(run$samples[c("colless", "gamma", "gammaSquared", paste0("lengthBelow", breaks))])
}

jobs <- c(63000 + 1:16, 64000 + 1:32)
cl <- makeCluster(nCore)
invisible(clusterEvalQ(cl, library("EvoTempo")))
clusterExport(cl, c("model5", "crown", "nExtant", "nFossil", "Join", "fixed", "startTree", "breaks", "Shape",
                    "Prepare", "Simulated", "Chain", "pieceDir"))
invisible(clusterEvalQ(cl, Prepare()))
pieces <- clusterApplyLB(cl, jobs, function(seed) {
  f <- file.path(pieceDir, paste0(seed, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  x <- if (seed < 64000) Simulated(seed, 500) else Chain(seed)
  saveRDS(x, paste0(f, ".tmp"))
  file.rename(paste0(f, ".tmp"), f)
  x
})
stopCluster(cl)

sim <- do.call(rbind, pieces[jobs < 64000])
chains <- do.call(rbind, pieces[jobs > 64000])
result <- data.frame(
  statistic = colnames(sim),
  sim = colMeans(sim), seSim = apply(sim, 2, stats::sd) / sqrt(nrow(sim)),
  mcmc = colMeans(chains), seMcmc = apply(chains, 2, stats::sd) / sqrt(nrow(chains))
)
se <- sqrt(result$seSim^2 + result$seMcmc^2)
result$z <- (result$mcmc - result$sim) / se
result$detectable <- 3.5 * se
utils::write.csv(result, file.path(outDir, "result.csv"), row.names = FALSE)
utils::write.csv(cbind(seed = jobs[jobs > 64000], chains), file.path(outDir, "chains.csv"), row.names = FALSE)
batches <- t(vapply(pieces[jobs < 64000], function(x) {
  c(colMeans(x), stats::setNames(apply(x, 2, stats::sd), paste("SD of", colnames(x))))
}, double(2 * ncol(sim))))
utils::write.csv(cbind(seed = jobs[jobs < 64000], batches), file.path(outDir, "simulations.csv"), row.names = FALSE)
print(result, digits = 3, row.names = FALSE)
cat("largest |z| of", nrow(result), "tests:", max(abs(result$z)), "\n")
