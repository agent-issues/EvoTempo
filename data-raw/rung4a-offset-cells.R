# Rung 4a: the cells of rung4a-branch-bins.R in the 96 chains of rung4a-offset.R
# (post hoc; see dev/plans/rung4-remaining.md).  Needs the chains in
# rung4a-offset/pieces/, which are not committed.
#   Rscript data-raw/rung4a-offset-cells.R
first <- utils::read.csv("data-raw/rung4a-branch-bins/result.csv")
files <- file.path("data-raw/rung4a-offset/pieces", paste0(46000 + 1:96, ".rds"))
share <- vapply(files, function(f) as.vector(readRDS(f)), double(nrow(first)))
cells <- first[c("branch", "bin", "reference", "seReference")]
cells$chain <- rowMeans(share)
cells$seChain <- apply(share, 1, stats::sd) / sqrt(ncol(share))
cells$z <- (cells$chain - cells$reference) / sqrt(cells$seChain^2 + cells$seReference^2)
cells <- cells[first$tested, ]
utils::write.csv(cells, "data-raw/rung4a-offset/cells.csv", row.names = FALSE)
cat("largest |z| of", nrow(cells), "cells:", max(abs(cells$z)), "\n")
