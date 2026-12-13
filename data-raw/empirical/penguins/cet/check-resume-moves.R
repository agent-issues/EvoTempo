# CET pipelines: do the move counts of a resumed segment follow common.R's
# AlignMoves() rule, through the real .TreeStats() hook (RecordingStats())?
# (#144; #145 review F1-F3.)  Runs on a five-tip tree with six binary
# characters, in seconds; needs no data and no Hamilton.
#
#   Rscript data-raw/empirical/penguins/cet/check-resume-moves.R [penguins|trilobites]
#
# 1. A chain run as two segments equals the uninterrupted chain, sample for
#    sample, when `tree` and `joint` are dropped at burn-in (gamma = 0, where
#    the default schedule has them; `minAcceptance` forces the drop), with one
#    chain and, where the pipeline restores them, with coupled chains.
# 2. A move switched on for the resumed segment runs in it; the dropped moves
#    stay dropped, also through a second resume.
# 3. A checkpoint written before the requested schedule was saved: a saved 0
#    of `tree` or `joint` stays 0, and a move switched on since runs.
# 4. Without a drop, `tree` or `joint` switched on for the resumed segment runs.
# Stops at the first failed check.  It reproduces run-chain.R's resume call
# and does not run run-chain.R itself, nor the trilobite adaptation segment.
suppressMessages(library(EvoTempo))
args <- commandArgs(trailingOnly = TRUE)
pipeline <- if (length(args)) args[[1]] else "penguins"
stopifnot(pipeline %in% c("penguins", "trilobites"))
source(file.path("data-raw", "empirical", pipeline, "cet", "common.R"))
coupled <- pipeline == "penguins"

# ((a:2,(b:1.5,f:0):1.5):1,(c:1.2,d:3.3):0.7); a, c fossils; f sampled ancestor
tree <- TempoTree(structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                    c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4), class = "phylo"))
par <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.3, s = 1, rate = 0.4)
model <- DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7, gamma = 0)
priors <- c(TempoPriors(), rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
priors <- priors[c("rate", "theta")]
set.seed(31)
chars <- matrix(sample(0:1, 5 * 6, replace = TRUE), 5)
base <- c(TempoMoves(tree, chars, model), nodeAge = 1, slide = 1)
stopifnot(all(base[c("tree", "joint", "node", "tip")] > 0))

# One segment, as run-chain.R runs it: a fresh one, or one resumed from `ckp`
# (the captured state of the segment before)
Segment <- function(moves, nIter, burnin = 0, ckp = NULL, nChain = 1, minAcceptance = 2) {
  .cet$records <- list()
  .cet$injected <- FALSE
  .cet$resume <- ckp
  run <- suppressWarnings(
    if (is.null(ckp)) {
      TempoMCMC(tree, model, par, priors, nIter = nIter, burnin = burnin, nSlice = 4,
                moves = moves, characters = chars, nChain = nChain,
                minAcceptance = minAcceptance)
    } else {
      TempoMCMC(ckp$st$tree, model, ckp$st$par, priors, nIter = nIter, burnin = 0,
                nSlice = 4, moves = moves, characters = chars, nChain = nChain,
                minAcceptance = minAcceptance)
    })
  stopifnot(is.null(ckp) || .cet$injected)
  list(run = run, ckp = .cet$captured)
}
Samples <- function(...) do.call(rbind, lapply(list(...), function(s) s$run$samples[
  , setdiff(names(s$run$samples), "iteration")]))
Check <- function(what, ok) {
  cat(if (ok) "ok  " else "FAIL", what, "\n")
  if (!ok) stop(what, call. = FALSE)
}
on <- function(s) names(s$run$moves)

for (nChain in c(1, if (coupled) 2)) {
  tag <- sprintf("[%s, nChain %d]", pipeline, nChain)
  # 1. Exact resume across a burn-in drop
  set.seed(11)
  whole <- Segment(base, nIter = 60, burnin = 120, nChain = nChain)
  set.seed(11)
  first <- Segment(base, nIter = 30, burnin = 120, nChain = nChain)
  Check(paste(tag, "burn-in drops tree and joint"),
        !any(c("tree", "joint") %in% on(first)) &&
          all(first$ckp$moves[c("tree", "joint")] == 0) &&
          !is.null(first$ckp$requested) &&
          all(first$ckp$requested[c("tree", "joint")] > 0))
  second <- Segment(base, nIter = 30, ckp = first$ckp, nChain = nChain)
  Check(paste(tag, "two segments equal the uninterrupted chain"),
        identical(Samples(first, second), Samples(whole)))
  Check(paste(tag, "dropped moves stay dropped on resume"),
        !any(c("tree", "joint") %in% on(second)))
  if (nChain > 1) {
    Check(paste(tag, "every level keeps its own drops"),
          identical(lapply(second$ckp$mc3$tune, `[[`, "moves"),
                    lapply(whole$ckp$mc3$tune, `[[`, "moves")))
    # Levels that differ: the forced drop zeroes both moves at every level,
    # so give the heated level its `tree` back in the checkpoint
    mixed <- first$ckp
    mixed$mc3$tune[[2]]$moves[["tree"]] <- 1
    uneven <- lapply(Segment(base, nIter = 30, ckp = mixed, nChain = nChain)$ckp$mc3$tune,
                     function(t) t$moves[c("tree", "joint")])
    Check(paste(tag, "levels with different drops are aligned one by one"),
          identical(unname(uneven[[1]]), c(0, 0)) && identical(unname(uneven[[2]]), c(1, 0)))
  }
  # 2. A move switched on at resume runs; drops survive a second resume
  withFnpr <- c(base, fnpr = 2)
  third <- Segment(withFnpr, nIter = 30, ckp = first$ckp, nChain = nChain)
  Check(paste(tag, "fnpr switched on at resume runs"),
        "fnpr" %in% on(third) && third$run$moves[["fnpr"]] == 2 &&
          !any(c("tree", "joint") %in% on(third)))
  fourth <- Segment(withFnpr, nIter = 30, ckp = third$ckp, nChain = nChain)
  Check(paste(tag, "and so through a second resume"),
        "fnpr" %in% on(fourth) && !any(c("tree", "joint") %in% on(fourth)))
  rescaled <- replace(withFnpr, "slide", 3)
  fifth <- Segment(rescaled, nIter = 30, ckp = third$ckp, nChain = nChain)
  Check(paste(tag, "a rescaled move takes its new count"), fifth$run$moves[["slide"]] == 3)
  # 3. A checkpoint without the requested schedule
  old <- first$ckp
  old$requested <- NULL
  sixth <- Segment(withFnpr, nIter = 30, ckp = old, nChain = nChain)
  Check(paste(tag, "old checkpoint: saved 0 of tree and joint stays 0; fnpr runs"),
        "fnpr" %in% on(sixth) && !any(c("tree", "joint") %in% on(sixth)))
  set.seed(11)
  first <- Segment(base, nIter = 30, burnin = 120, nChain = nChain)
  old <- first$ckp
  old$requested <- NULL
  seventh <- Segment(base, nIter = 30, ckp = old, nChain = nChain)
  Check(paste(tag, "old checkpoint: two segments equal the uninterrupted chain"),
        identical(Samples(first, seventh), Samples(whole)))
  # 4. No drop (minAcceptance = 0): tree switched on at resume runs
  noTree <- replace(base, "tree", 0)
  set.seed(12)
  a <- Segment(noTree, nIter = 30, burnin = 120, nChain = nChain, minAcceptance = 0)
  b <- Segment(base, nIter = 30, ckp = a$ckp, nChain = nChain, minAcceptance = 0)
  Check(paste(tag, "tree switched on at resume runs when it was not dropped"),
        !"tree" %in% on(a) && all(c("tree", "joint") %in% on(b)))
}

# AlignMoves() itself
cur <- c(tree = 1, node = 2, joint = 1, fnpr = 3)
Check("AlignMoves(): dropped stays dropped, the rest is the current schedule",
      identical(AlignMoves(c(tree = 0, node = 5, joint = 1), cur, c(tree = 1, node = 5, joint = 1)),
                c(tree = 0, node = 2, joint = 1, fnpr = 3)))
Check("AlignMoves(): a move not requested then is not a drop",
      identical(AlignMoves(c(tree = 0, node = 2, joint = 1), cur, c(tree = 0, node = 2, joint = 1)),
                cur))
Check("AlignMoves(): no requested schedule, a saved 0 of tree or joint stays 0",
      identical(AlignMoves(c(tree = 0, node = 2, joint = 0, fnpr = 0), cur),
                c(tree = 0, node = 2, joint = 0, fnpr = 3)))
Check("AlignMoves(): a move the checkpoint has and this EvoTempo lacks is an error",
      inherits(try(AlignMoves(c(tree = 1, warp = 1), cur), silent = TRUE), "try-error"))
cat("all checks passed\n")
