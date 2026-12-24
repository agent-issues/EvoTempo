# Rung 4a: is the offset seen by rung4a-branch-bins.R there in new chains? (#4)
# Pre-registered in dev/plans/rung4-remaining.md.  From the package root, with
# EvoTempo installed, after rung4a-branch-bins.R:
#   Rscript data-raw/rung4a-offset.R [nCore]
# Finished chains are kept in rung4a-offset/pieces/, so that a run that is
# stopped goes on from there.
lines <- readLines("data-raw/rung4a-branch-bins.R")
eval(parse(text = lines[seq_len(grep("^# Sums over draws", lines) - 1)]))
first <- utils::read.csv(file.path(outDir, "result.csv"))
outDir <- "data-raw/rung4a-offset"
pieceDir <- file.path(outDir, "pieces")
dir.create(pieceDir, recursive = TRUE, showWarnings = FALSE)

jobs <- 46000 + 1:96
cl <- makeCluster(nCore)
invisible(clusterEvalQ(cl, library("EvoTempo")))
clusterExport(cl, c("fixture", "model", "Prepare", "Chain", "pieceDir"))
invisible(clusterEvalQ(cl, Prepare()))
pieces <- clusterApplyLB(cl, jobs, function(seed) {
  f <- file.path(pieceDir, paste0(seed, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  x <- Chain(seed)
  saveRDS(x, paste0(f, ".tmp"))
  file.rename(paste0(f, ".tmp"), f)
  x
})
stopCluster(cl)

# Mean log tempo of each branch, minus the reference's; then over branches
x <- EvoTempo:::.Setup(fixture$truth, model)$grid$x
reference <- tapply(first$reference * x[first$bin], first$branch, sum)
offsets <- t(vapply(pieces, function(share) as.vector(share %*% x) - reference, double(length(reference))))
Test <- function(d) c(offset = mean(d), se = stats::sd(d) / sqrt(length(d)))
result <- as.data.frame(t(cbind(Test(rowMeans(offsets)), apply(offsets, 2, Test))))
result$z <- result$offset / result$se
result <- cbind(branch = c("all", seq_along(reference)), result)
utils::write.csv(result, file.path(outDir, "result.csv"), row.names = FALSE)
utils::write.csv(cbind(seed = jobs, offsets), file.path(outDir, "chains.csv"), row.names = FALSE)
print(result, digits = 3, row.names = FALSE)
