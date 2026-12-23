# Rung 4b, psi: one free parameter against its exact posterior (#4)
# Pre-registered in dev/plans/rung4b-psi-oracle.md.  From the package root, with
# EvoTempo installed:
#   Rscript data-raw/rung4b-psi-oracle.R [nCore]
# Each finished chain is kept in rung4b-psi-results/chains/, so that a run that is
# stopped goes on from there.
library("EvoTempo")
library("parallel")

nCore <- as.integer(c(commandArgs(trailingOnly = TRUE), "2")[[1]])
outDir <- "data-raw/rung4b-psi-results"
chainDir <- file.path(outDir, "chains")
dir.create(chainDir, recursive = TRUE, showWarnings = FALSE)
probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)

fixture <- readRDS("data-raw/rung5-results/rung4b.rds")
model <- fixture$model
model$location <- "mean"
model$scheme <- "sqra"
prior <- TempoPriors()["psi"]
arms <- list(character = fixture$character, none = NULL)

# Exact posterior of log psi: quantiles, mean, and density at the median
Exact <- function(character, by = 1L) {
  lx <- seq(log(0.1) - 2.5, log(0.1) + 2.5, length.out = 401)[seq(1, 401, by = by)]
  logPost <- vapply(lx, function(l) {
    par <- fixture$truth
    par[["psi"]] <- exp(l)
    TreeLikelihood(fixture$tt, par, model, character = character) + prior$psi(exp(l)) + l
  }, 0)
  dens <- exp(logPost - max(logPost))
  mid <- (dens[-1] + dens[-length(dens)]) / 2
  cdf <- c(0, cumsum(mid)) / sum(mid)
  q <- approx(cdf, lx, probs, ties = "ordered")$y
  c(q, sum(lx * dens) / sum(dens), approx(lx, dens / sum(mid * diff(lx)), q[[3]])$y)
}
exact <- vapply(arms, Exact, double(7))
gridError <- exact - vapply(arms, Exact, double(7), by = 2L)

jobs <- rbind(data.frame(arm = "character", seed = 51000 + 1:64), data.frame(arm = "none", seed = 52000 + 1:32))
cl <- makeCluster(nCore)
invisible(clusterEvalQ(cl, library("EvoTempo")))
clusterExport(cl, c("fixture", "model", "prior", "arms", "exact", "jobs", "chainDir"))
chains <- do.call(rbind, clusterApplyLB(cl, seq_len(nrow(jobs)), function(j) {
  chainFile <- file.path(chainDir, paste0(jobs$seed[[j]], ".rds"))
  if (file.exists(chainFile)) return(readRDS(chainFile))
  arm <- jobs$arm[[j]]
  character <- arms[[arm]]
  set.seed(jobs$seed[[j]])
  psi <- TempoMCMC(
    fixture$tt, model, fixture$truth, prior, nIter = 20000, burnin = 200, nSlice = 20,
    moves = c(tree = 1, node = 2, tip = 2, branch = 2, joint = 0, shift = 0),
    characters = if (!is.null(character)) matrix(character), minAcceptance = 0
  )$samples$psi
  x <- c(length(psi), colMeans(outer(log(psi), exact[1:5, arm], "<=")), mean(log(psi)))
  saveRDS(x, paste0(chainFile, ".tmp"))
  file.rename(paste0(chainFile, ".tmp"), chainFile)
  x
}))
stopCluster(cl)
colnames(chains) <- c("n", paste0("below", probs), "meanLog")
chains <- cbind(jobs, chains)
utils::write.csv(chains, file.path(outDir, "chains.csv"), row.names = FALSE)

result <- do.call(rbind, lapply(names(arms), function(arm) {
  x <- as.matrix(chains[chains$arm == arm, -(1:3)])
  ref <- c(probs, exact[6, arm])
  se <- apply(x, 2, stats::sd) / sqrt(nrow(x))
  data.frame(arm = arm, quantity = colnames(x), exactLogPsi = exact[1:6, arm], gridError = gridError[1:6, arm],
             reference = ref, estimate = colMeans(x), se = se, z = (colMeans(x) - ref) / se)
}))
utils::write.csv(result, file.path(outDir, "result.csv"), row.names = FALSE)
print(result, digits = 3, row.names = FALSE)
cat("largest |z| of the 10 tests:", max(abs(result$z[result$quantity != "meanLog"])), "\n")

# Offset of the median of log psi: minus the excess below it, over the density there
median <- result[result$quantity == "below0.5", ]
density <- exact[7, median$arm]
offset <- data.frame(arm = median$arm, offset = -(median$estimate - 0.5) / density, se = median$se / density)
offset$lower <- offset$offset - 1.96 * offset$se
offset$upper <- offset$offset + 1.96 * offset$se
utils::write.csv(offset, file.path(outDir, "median-offset.csv"), row.names = FALSE)
print(offset, digits = 3, row.names = FALSE)
