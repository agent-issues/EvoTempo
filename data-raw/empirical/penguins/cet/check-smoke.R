# Penguin CET pipeline: checks on a smoke run (smoke.sh).
#
#   [CET_MKV=<variant>] Rscript data-raw/empirical/penguins/cet/check-smoke.R <W>
#
# Reports seconds per iteration per cell, acceptance rates, and whether the
# resumed chain (two segments) equals the uninterrupted one (one segment).
# Stops with an error if the character log-likelihood that a chain used
# (charLL) differs by more than 1e-8 from CetMk() on the recorded
# state (at its alpha), at any sample of the five chains: a chain that scored its characters
# in another way, such as by a cache that bypasses the rebound MkLikelihood(),
# would have another target (#70).
# CET_MKV must be the one the smoke ran with: a non-default variant is part
# of the chain labels (run-chain.R).  Run from the package root with the
# EvoTempo build of the smoke.
suppressMessages(library("EvoTempo"))
source("data-raw/empirical/penguins/cet/common.R")
# Every segment is checked, whatever cap bayes-factors.R was given
Sys.unsetenv(c("CET_MAX_SEG", "CET_MAX_SEG_RUNG"))
args <- commandArgs(trailingOnly = TRUE)
W <- if (length(args)) args[[1]] else "/nobackup/pjjg18/evotempo-penguin-cet"
mkv <- Sys.getenv("CET_MKV", "pattern")
sfx <- if (mkv == "pattern") "" else paste0("_mkv", mkv)
labels <- paste0(c("b0g0", "b0g1", "b1g0", "b1g1"), sfx)
cells <- c("b0g0", "b0g1", "b1g0", "b1g1")
timing <- do.call(rbind, lapply(labels, function(l) {
  acc <- read.csv(file.path(W, "smoke", paste0(l, "_run1"), "acceptance.csv"))
  seg <- unique(acc[, c("segment", "secs", "burnin")])
  smp <- do.call(rbind, lapply(sort(Sys.glob(file.path(W, "smoke", paste0(l, "_run1"),
                                                        "seg*_samples.csv"))), read.csv))
  data.frame(cell = cells[match(l, labels)], segment = seg$segment, secs = seg$secs,
             iterations = 100 + seg$burnin,
             secsPerIteration = seg$secs / (100 + seg$burnin),
             finalLogPost = tapply(smp$logPost, smp$segment, utils::tail, 1)[seg$segment],
             finalCharLL = tapply(smp$charLL, smp$segment, utils::tail, 1)[seg$segment])
}))
print(timing, row.names = FALSE)
write.csv(timing, file.path(W, "smoke", "timing.csv"), row.names = FALSE)
acc <- do.call(rbind, lapply(labels, function(l) {
  a <- read.csv(file.path(W, "smoke", paste0(l, "_run1"), "acceptance.csv"))
  cbind(cell = cells[match(l, labels)], a)
}))
wide <- reshape(acc[acc$segment == 2, c("cell", "move", "rate")], idvar = "move",
                timevar = "cell", direction = "wide")
print(wide, row.names = FALSE, digits = 3)
write.csv(acc, file.path(W, "smoke", "acceptance.csv"), row.names = FALSE)
b11 <- paste0("b1g1", sfx, "_run1")
a <- read.csv(file.path(W, "smoke", b11, "seg0002_samples.csv"))
b <- read.csv(file.path(W, "smoke-identity", b11, "seg0001_samples.csv"))
b <- b[b$iteration > 100, ]
cols <- setdiff(intersect(names(a), names(b)), c("iteration", "segment"))
diff <- max(abs(as.matrix(a[, cols]) - as.matrix(b[, cols])), na.rm = TRUE)
ta <- readLines(file.path(W, "smoke", b11, "seg0002_trees.nwk"))
tb <- utils::tail(readLines(file.path(W, "smoke-identity", b11, "seg0001_trees.nwk")), 10)
cat(sprintf("Resume check: max |difference| over %d samples x %d columns = %g; trees identical: %s\n",
            nrow(a), length(cols), diff, identical(ta, tb)))
if (!(diff == 0) || !identical(ta, tb)) stop("The resumed chain differs from the uninterrupted one")
# alpha (#47) is sampled: a column that varies, and a move that was accepted
if (.cet$nRateCat > 1L) {
  alphaOk <- vapply(labels, function(l) {
    d <- file.path(W, "smoke", paste0(l, "_run1"))
    x <- unlist(lapply(SegFiles(d), function(f) read.csv(f)$alpha))
    m <- acc[acc$cell == cells[match(l, labels)] & acc$move == "alpha", ]
    cat(sprintf("alpha, %s: %d samples in [%.3f, %.3f]; acceptance %s\n", l, length(x), min(x),
                max(x), paste(format(m$rate, digits = 3), collapse = ", ")))
    length(unique(x)) > 1L && nrow(m) > 0L && any(m$rate > 0)
  }, NA)
  if (!all(alphaOk)) stop("alpha is not sampled in ", paste(labels[!alphaOk], collapse = ", "))
}

# charLL against CetMk() on the recorded states, as bayes-factors.R eval
CharLLError <- function(dir) {
  ckpFile <- file.path(dir, "checkpoint.rds")
  ckp <- readRDS(ckpFile)
  stopifnot(identical(ckp$mkv, mkv), identical(CharModelOf(ckp), CharModelTag()))
  grid <- EvalGrid(ckp, ckpFile)
  dat <- LoadPenguins(ckp$startTree)
  smp <- do.call(rbind, lapply(SegFiles(dir), read.csv))
  states <- unlist(lapply(SegFiles(dir, "states.rds"), readRDS), recursive = FALSE)
  stopifnot(length(states) > 0, length(states) == nrow(smp))
  own <- vapply(states, function(st) {
    stopifnot(identical(st$tree$tipLabel, dat$characters$tipLabel))
    x <- TempoGrid(grid$nBin, c(-grid$zMax, grid$zMax), st$par$s, ckp$location)$x
    len <- get(".CharacterLengths", .ns)(st$tree, x, st$paths, st$par$rate, ckp$gamma)
    CetMk(st$tree, dat$characters, len, alpha = st$par$alpha, power = 1)
  }, 0)
  data.frame(chain = file.path(basename(dirname(dir)), basename(dir)), states = length(own),
             maxError = max(abs(own - smp$charLL)))
}
charLL <- do.call(rbind, lapply(
  c(file.path(W, "smoke", paste0(labels, "_run1")), file.path(W, "smoke-identity", b11)),
  CharLLError
))
cat("charLL against CetMk() on the recorded states:\n")
print(charLL, row.names = FALSE, digits = 3)
bad <- !(charLL$maxError <= 1e-8)
if (any(bad)) {
  stop("charLL is not CetMk() of the recorded states in ",
       paste(charLL$chain[bad], collapse = ", "))
}
