# Rung 5: tempo occupancy and jumps, prior-only MCMC against the simulator (#5)
# Pre-registered in dev/plans/rung5-paths.md.  From the package root, with
# EvoTempo installed:
#   Rscript data-raw/rung5-paths.R [nCore]
# Finished pieces are kept in rung5-paths-results/pieces/, so that a run that is
# stopped goes on from there.
library("EvoTempo")
library("parallel")

nCore <- as.integer(c(commandArgs(trailingOnly = TRUE), "2")[[1]])
outDir <- "data-raw/rung5-paths-results"
pieceDir <- file.path(outDir, "pieces")
dir.create(pieceDir, recursive = TRUE, showWarnings = FALSE)

# Model, counts, prior medians and Join() of rung5-validation.R
Sys.setenv(EVOTEMPO_GRID = "default")
lines <- readLines("data-raw/rung5-validation.R")
eval(parse(text = lines[grep("^  suffix <- ", lines):(grep("^  Simulate <- function", lines) - 1)]))
fixed <- as.list(exp(meanlog5))
startTree <- readRDS("data-raw/rung5-results/rung5-K26.rds")$startTree

Prepare <- function() {
  ns <- asNamespace("EvoTempo")
  # A branch's "clock" becomes the statistic that `gamma` names: 0, its jumps;
  # otherwise the time in that bin
  Clock <- function(history, edge, from = NULL, to = NULL, gamma = 1, rate = 1) {
    path <- history$paths[[edge]]
    if (gamma == 0) return(sum(path$t[-1] > from & path$t[-1] <= to))
    breaks <- c(path$t, history$edges$end[[edge]])
    n <- length(breaks)
    time <- pmax(pmin(breaks[-1], to) - pmax(breaks[-n], from), 0)
    sum(time[path$x == gridX[[gamma]]])
  }
  # Jumps and branches, as further columns of the samples
  TreeStats <- ns$.TreeStats
  WithJumps <- function(tree, lengths = NULL, inverse = NULL) {
    nodes <- setdiff(ns$.PathNodes(tree), tree$root)
    len <- tree$age[tree$parent[nodes]] - tree$age[nodes]
    paths <- if (!is.null(lengths)) parent.frame()$st$paths[nodes]
    jumps <- if (is.null(paths)) NA else sum(vapply(paths, function(p) length(p$t), 0L))
    c(TreeStats(tree, lengths, inverse), jumps = jumps, nBranch = sum(len > 0))
  }
  utils::assignInNamespace("BranchClock", Clock, ns = "EvoTempo")
  utils::assignInNamespace(".TreeStats", WithJumps, ns = "EvoTempo")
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
    joint <- Join(h[[1]], h[[2]], set$grid$x[k])
    Total <- function(gamma) sum(attr(ReconstructedTree(joint, gamma = gamma), "characterLength"))
    len <- ReconstructedTree(joint, gamma = 0)$edge.length
    jumps <- Total(0)
    c(vapply(seq_along(gridX), Total, 0) / sum(len), jumps, jumps^2, jumps / sum(len > 0))
  }))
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
  jumps <- run$samples$jumps
  occupancy <- run$occupancy / rowSums(run$occupancy)
  colMeans(cbind(occupancy, jumps, jumps^2, jumps / run$samples$nBranch))
}

gridX <- EvoTempo:::.Setup(fixed, model5)$grid$x
jobs <- c(61000 + 1:16, 62000 + 1:32)
cl <- makeCluster(nCore)
invisible(clusterEvalQ(cl, library("EvoTempo")))
clusterExport(cl, c("model5", "crown", "nExtant", "nFossil", "Join", "fixed", "startTree", "gridX", "Prepare",
                    "Simulated", "Chain", "pieceDir"))
invisible(clusterEvalQ(cl, Prepare()))
pieces <- clusterApplyLB(cl, jobs, function(seed) {
  f <- file.path(pieceDir, paste0(seed, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  x <- if (seed < 62000) Simulated(seed, 500) else Chain(seed)
  saveRDS(x, paste0(f, ".tmp"))
  file.rename(paste0(f, ".tmp"), f)
  x
})
stopCluster(cl)

sim <- do.call(rbind, pieces[jobs < 62000])
chains <- do.call(rbind, pieces[jobs > 62000])
result <- data.frame(
  statistic = c(paste0("share of bin ", seq_along(gridX)), "jumps", "jumps squared", "jumps per branch"),
  sim = colMeans(sim), seSim = apply(sim, 2, stats::sd) / sqrt(nrow(sim)),
  mcmc = colMeans(chains), seMcmc = apply(chains, 2, stats::sd) / sqrt(nrow(chains))
)
result$z <- (result$mcmc - result$sim) / sqrt(result$seSim^2 + result$seMcmc^2)
result$tested <- c(result$sim[seq_along(gridX)] >= 0.001, TRUE, TRUE, TRUE)
utils::write.csv(result, file.path(outDir, "result.csv"), row.names = FALSE)
utils::write.csv(cbind(seed = jobs[jobs > 62000], chains), file.path(outDir, "chains.csv"), row.names = FALSE)
print(result, digits = 3, row.names = FALSE)
cat("largest |z| of", sum(result$tested), "tests:", max(abs(result$z[result$tested])), "\n")
