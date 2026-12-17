# Hymenoptera CET pipeline: Bayes factors between the four (beta, gamma) cells,
# as the penguin pipeline's bayes-factors.R (after #103, #104, #105 and the #107
# review).  Hymenoptera: the tree-only term (Holometabola constraint and
# calibration), the root age prior and the prior of alpha (the shape of the
# Gamma rates among characters, a parameter shared by every cell) are the same
# at every model point and cancel in the bridges; eval adds them in its logPost
# check, and keeps the tree term in cross.csv (treeTerm) and the alpha prior in
# logPrior.  The character log-likelihood at each gamma is evaluated at the
# state's alpha.
#
#   Rscript data-raw/empirical/hymenoptera/cet/bayes-factors.R eval <chain dir>
#   Rscript data-raw/empirical/hymenoptera/cet/bayes-factors.R combine <run root>
#
# Procedure (README.md, "Bayes factors"): rung 7 (data-raw/rung7-power.R)
# compared cells on a fixed true tree, combining tree-only evidence by
# quadrature, a character-power stepping-stone ladder, and a two-sample bridge
# between the (0,1) and (1,1) posteriors.  With tree uncertainty the first two
# have no counterpart (the tree-only evidence would integrate over every
# labelled time tree), but the bridge does: all four cells share one state
# space x = (time tree, tip ages, tempo paths and bins, lambda, mu, psi, theta,
# s, rate, alpha) and one prior on it, so for cells A and B
#   log q_B(x) - log q_A(x) = [log p(T, paths | Theta, beta_B)
#                               - log p(T, paths | Theta, beta_A)]
#                            + [log Mkv(D | T, paths, rate, gamma_B)
#                               - log Mkv(D | T, paths, rate, gamma_A)],
# both terms computable at any recorded state, and two-sample bridge sampling
# (Meng & Wong 1996; BridgeTwo() as rung 7) on draws from both posteriors
# estimates log Z_B / Z_A, the Bayes factor for all the data (characters, tip
# ages, sampled ancestors) with the tree integrated out by the MCMC.
#
# - Edges: beta at gamma = 0 and 1; gamma at beta = 0 and 1.  The square
#   closes: e(00->10) + e(10->11) - e(00->01) - e(01->11) = 0 up to error.
#   This checks the four bridges against each other, not the cells: each
#   cell's log Z enters two edges with opposite signs, so an error in one
#   cell's log Z (chains that have not converged, a missed mode) cancels
#   exactly, as does a bias common to both gamma edges (penguin #68; R107-4).
# - Replicates per cell (#159, as penguin #68): combine also estimates each
#   cell's log Z relative to a neighbour from one replicate chain of the cell at
#   a time, against the pooled chains of the neighbour (the cell at the other
#   end of an edge, or the nearest ladder rung), and prints and writes
#   (logz-replicates.csv) the spread over the cell's replicates.  Replicates
#   that sample one posterior agree within their SEs; this is the check on a
#   single cell that the closure cannot give.  It cannot see an error shared by
#   all of a cell's replicates.
# - Error: the iterative-bridge relative-MSE SE (Fruhwirth-Schnatter 2004),
#   which rung 7 found ~1.6x too small, and the spread of the edge estimated
#   from each replicate pair separately (rep k of A with rep k of B).
# - Overlap: if an edge's bridge weights have ESS < 100, or the two one-sided
#   importance estimates differ by > 2 nats, or the square fails to close by
#   > 3 SE, run ladder rungs at intermediate model values along that edge
#   (DCETModel() takes numeric beta and gamma; run-chain.R cell label such as
#   b1g0.5).  combine then bridges consecutive rungs and sums them (a
#   model-index stepping-stone path).  Rungs found under <run root> are used
#   automatically.
# - Character-power chains (CET_POWER = t, labels <cell>_t<t>), if present,
#   give log p(characters | tip ages, cell) by stepping-stone, the quantity
#   that RevBayes's powerPosterior() estimates for the morphology-only UCLN
#   comparator; that is the only cross-framework comparison (the RevBayes and
#   EvoTempo tree densities differ in conventions, so full-data evidences are
#   not comparable across programs).
#
# `eval` writes <chain dir>/cross.csv: for every recorded state (after
# dropping CET_BF_BURN, default 0.25, of each chain) the log augmented density
# at each beta and the character log-likelihood at each gamma that occur among
# the chains under the same root (CET_BF_BETAS / CET_BF_GAMMAS override), and
# two checks per state: `check`, the recomputed log posterior minus the chain's
# logPost, and `checkChar`, the recomputed character log-likelihood minus the
# chain's charLL (which the power-0 check cannot see).  It writes cross.csv
# only when both are within CET_BF_TOL (default 1e-4) for every state
# (temporary file, then rename), and otherwise removes any earlier cross.csv
# and stops; `combine` refuses any cross.csv whose checks exceed CET_BF_TOL or
# that has no checkChar column (written before #104).  This ports the
# trilobite pipeline's A2 (review of #91).  The default tolerance is the
# penguin pipeline's: on the penguin production chains (200 000 iterations)
# the recomputed log posterior differs from the chain's by up to 1.1e-5, about
# 5e-9 relative, which is drift in the chain's running value; a wrong target
# differs by nats (#104).  Hymenoptera log posteriors are about four times
# larger in magnitude (-8000 against -2000), so drift of the same relative size
# would be about 4e-5.
#
# `combine` checks the chains it finds against the expected set: the launch
# record <run root>/launch.csv (cell, reps, optional power and mkv; one row per
# launched group, e.g. each ladder rung), or without one the production launch
# of 4 cells x CET_BF_REPS (default 4) replicates.  It stops if an expected
# chain has no complete segment, if an expected power-1 chain has no cross.csv,
# or if it finds a chain the record does not list; CET_BF_ALLOW_MISSING (chain
# labels) is the only, explicit, opt-out (#101).
#
# #103 review: eval records what it read (evalSamples, evalSegMd5, an md5 of
# the seg*_samples.csv files) and combine refuses a cross.csv whose chain has
# changed since, or that records nothing; every chain used must be complete
# (last progress.txt line; CET_BF_ALLOW_INCOMPLETE names exceptions) (R103-2).
# combine deletes bayes-factors.csv, model-probabilities.csv, closure.txt,
# chains-used.csv (and bf-steps.csv, small-squares.csv, logz-replicates.csv)
# first, so a stop leaves no output of an earlier run (R103-3);
# a chain left out is left out everywhere, and combine stops if that leaves a
# power ladder incomplete (R103-4); chains-used.csv lists every chain and its
# role (R103-12); LogQ() names a missing column (R103-13).  With #104, eval
# also records its tolerance (evalTol), and combine applies the stricter of it
# and its own CET_BF_TOL.
# CET_MAX_SEG / CET_MAX_SEG_RUNG cap the segments read (common.R, SegCap();
# #107 review, R107-9); eval and combine must use the same caps, which the
# fingerprint check enforces.
if (nzchar(Sys.getenv("CET_LOAD_ALL"))) {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
} else {
  suppressMessages(library(EvoTempo))
}
source("data-raw/empirical/hymenoptera/cet/common.R")
args <- commandArgs(trailingOnly = TRUE)
burn <- as.numeric(Sys.getenv("CET_BF_BURN", "0.25"))
tol <- as.numeric(Sys.getenv("CET_BF_TOL", "1e-4"))
stopifnot("CET_BF_TOL must be a positive number" = isTRUE(tol > 0))

# ParseLabel() and Chains() are in common.R (shared with run-chain.R, #75)
# Both read segments 1..CET_MAX_SEG (common.R, SegFiles(); default all)
LoadSamples <- function(dir) {
  smp <- do.call(rbind, lapply(SegFiles(dir), utils::read.csv))
  keep <- seq_len(nrow(smp)) > floor(burn * nrow(smp))
  list(samples = smp, keep = keep)
}
LoadStates <- function(dir) {
  unlist(lapply(SegFiles(dir, "states.rds"), readRDS), recursive = FALSE)
}
# A state that the model at (beta, gamma) cannot score numerically (a failed
# solve signals `infeasibleProposal`) has density 0; any other error stops
LogAugAt <- function(state, beta, gamma) {
  model <- CetModel(beta, gamma)
  tryCatch(
    get(".LogAugmented", .ns)(
      state$tree, get(".Precompute", .ns)(state$tree, state$par, model),
      state$paths, state$bin
    ),
    infeasibleProposal = function(e) -Inf
  )
}
# Unpowered character log-likelihood (Mkv correction and Gamma mixture at the
# state's alpha), without the tree term, as charLL in seg*_samples.csv
CharLLAt <- function(state, gamma, characters) {
  model <- CetModel(0, gamma)
  if (identical(model$grid, "x")) stop("bayes-factors.R does not yet evaluate x-grid chains (#146)")
  x <- TempoGrid(model$nBin, model$zRange, state$par$s)$x
  CetMk(state$tree, characters,
        get(".CharacterLengths", .ns)(state$tree, x, state$paths, state$par$rate, gamma),
        alpha = state$par$alpha, power = 1, treeTerm = FALSE)
}

if (args[[1]] == "eval") {
  dir <- args[[2]]
  me <- ParseLabel(basename(dir))
  if (is.null(me)) stop("not a chain directory of run-chain.R: ", dir)
  # Evaluate under the chain's own Mkv variant (its label, and its checkpoint
  # if present), not this job's CET_MKV (#74)
  if (nzchar(Sys.getenv("CET_MKV")) && Sys.getenv("CET_MKV") != me$mkv) {
    stop(sprintf("CET_MKV is %s, but chain %s has mkv %s", Sys.getenv("CET_MKV"),
                 basename(dir), me$mkv))
  }
  ckpFile <- file.path(dir, "checkpoint.rds")
  ckp <- if (file.exists(ckpFile)) readRDS(ckpFile)
  if (!is.null(ckp$mkv) && ckp$mkv != me$mkv) {
    stop(sprintf("%s records mkv %s, but its label says %s", ckpFile, ckp$mkv, me$mkv))
  }
  .cet$mkv <- me$mkv
  all <- Chains(dirname(dir))
  all <- all[all$mkv == me$mkv, ]
  betas <- if (nzchar(Sys.getenv("CET_BF_BETAS"))) {
    as.numeric(strsplit(Sys.getenv("CET_BF_BETAS"), ",")[[1]])
  } else sort(unique(all$beta))
  gammas <- if (nzchar(Sys.getenv("CET_BF_GAMMAS"))) {
    as.numeric(strsplit(Sys.getenv("CET_BF_GAMMAS"), ",")[[1]])
  } else sort(unique(all$gamma))
  # The chain's own start tree (run-chain.R records it): the character rows
  # follow its tip order, and chains start from different trees (#89 review)
  startTree <- if (is.null(ckp$startTree)) referenceTree else ckp$startTree
  if (!is.null(ckp$startTreeMd5) && unname(tools::md5sum(startTree)) != ckp$startTreeMd5) {
    stop(sprintf("%s has changed since chain %s started from it", startTree, basename(dir)))
  }
  if (!is.null(ckp) && !identical(ckp$nRateCat, .cet$nRateCat)) {
    stop(sprintf("%s records %s Gamma rate categories; common.R has %d", ckpFile,
                 format(ckp$nRateCat), .cet$nRateCat))
  }
  dat <- LoadHymenoptera(startTree)
  # Pre-#116 (CET_FBD_SCALE = "lineage", retired) the FBD prior depended on
  # beta, so each beta's log prior was written to cross.csv as prior_b<beta>.
  # Under the mean-rate model (#116) the prior no longer depends on beta, so
  # every prior_b<beta> column equals logPrior and the eval could use a single
  # CetPriors(); the per-beta columns are kept for binary compatibility with
  # existing cross.csv files and with LogQ()'s prior_b<beta> lookup below.
  priorsAt <- lapply(betas, CetPriors)
  priors <- CetPriors(me$beta)
  for (v in c("fbdScale", "sMax", "holoCal")) {
    if (!is.null(ckp[[v]]) && !identical(ckp[[v]], .cet[[v]])) {
      stop(sprintf("%s records %s = %s; this eval has %s (set the same CET_* variable)", ckpFile, v,
                   format(ckp[[v]]), format(.cet[[v]])))
    }
  }
  fp <- SegmentFingerprint(dir)
  s <- LoadSamples(dir)
  states <- LoadStates(dir)
  stopifnot(length(states) == nrow(s$samples))
  sameTips <- vapply(states, function(st) identical(st$tree$tipLabel, rownames(dat$cells)), TRUE)
  if (!all(sameTips)) {
    stop(sprintf("%s: %d of %d states have a tip order other than the character rows of %s",
                 basename(dir), sum(!sameTips), length(states), startTree))
  }
  stopifnot(identical(dat$characters$tipLabel, rownames(dat$cells)))
  idx <- which(s$keep)
  t0 <- proc.time()[["elapsed"]]
  out <- do.call(rbind, lapply(idx, function(i) {
    st <- states[[i]]
    aug <- vapply(betas, function(b) LogAugAt(st, b, me$gamma), 0)
    chr <- vapply(gammas, function(g) CharLLAt(st, g, dat$characters), 0)
    # Parameters, joint FBD-rate prior and alpha prior included
    lp <- CetLogPrior(st$par, priors)
    # The chain's logPost includes the root age prior (TempoMCMC() adds the
    # prior of a free start age; CetMoves() sets rootAge = 1) and the tree
    # term; both are the same for every model point and cancel in the Bayes
    # factors, but the check needs them (as the penguin pipeline, #67).
    # logPrior means the same in the chain's seg*_samples.csv, which has the
    # root age prior and the tree term as separate columns (logRootPrior,
    # treeTerm).
    la <- CetAgePriors()$root(get(".StartAge", .ns)(st$tree))
    tt <- TreeTerm(st$tree)
    # charLL in seg*_samples.csv is the unpowered character log-likelihood
    # without the tree term (common.R, RecordingStats())
    ownChar <- CharLLAt(st, me$gamma, dat$characters)
    own <- LogAugAt(st, me$beta, me$gamma) + me$power * ownChar + tt + lp + la
    lpB <- vapply(priorsAt, function(pr) CetLogPrior(st$par, pr), 0)
    c(sample = i, setNames(aug, paste0("aug_b", vapply(betas, FormatValue, ""))),
      setNames(chr, paste0("chr_g", vapply(gammas, FormatValue, ""))),
      setNames(lpB, paste0("prior_b", vapply(betas, FormatValue, ""))), logPrior = lp,
      treeTerm = tt, check = own - s$samples$logPost[i], checkChar = ownChar - s$samples$charLL[i])
  }))
  worst <- max(abs(out[, c("check", "checkChar")]))
  cat(sprintf("%s: %d states, %.1f s; max |own - logPost| = %.3g, max |own - charLL| = %.3g\n",
              basename(dir), nrow(out), proc.time()[["elapsed"]] - t0, max(abs(out[, "check"])),
              max(abs(out[, "checkChar"]))))
  # What this eval read (#103 review, R103-2): combine compares it with the
  # chain's seg*_samples.csv files and refuses a cross.csv whose chain changed;
  # evalTol is the tolerance of this eval, and combine applies the stricter of
  # it and its own CET_BF_TOL
  fpAfter <- SegmentFingerprint(dir)
  if (!identical(fp, fpAfter) || fp$samples != nrow(s$samples)) {
    unlink(file.path(dir, "cross.csv"))
    stop(sprintf("%s: the segment files changed while eval read them (%d samples, then %d); no cross.csv written",
                 basename(dir), fp$samples, fpAfter$samples))
  }
  out <- as.data.frame(out)
  out$evalSamples <- fp$samples
  out$evalSegMd5 <- fp$md5
  out$evalTol <- tol
  # Write cross.csv only after the checks pass, so that a failed eval cannot
  # leave a file that combine would use (#104; trilobite A2)
  crossFile <- file.path(dir, "cross.csv")
  if (!isTRUE(worst <= tol)) {
    unlink(crossFile)
    stop(sprintf("recomputed log posterior or charLL differs from the chain's by %.3g > CET_BF_TOL = %g; no cross.csv written",
                 worst, tol))
  }
  tmp <- tempfile("cross-", tmpdir = dir, fileext = ".csv")
  utils::write.csv(out, tmp, row.names = FALSE)
  stopifnot(file.rename(tmp, crossFile))
  quit(save = "no")
}

# ---- combine ---------------------------------------------------------------------
# Two-sample bridge for log(Z1 / Z0) from l = log(q1 / q0) at draws from
# posterior 0 (l0) and posterior 1 (l1); as rung 7
BridgeTwo <- function(l0, l1) {
  n0 <- length(l0)
  n1 <- length(l1)
  s0 <- n0 / (n0 + n1)
  s1 <- n1 / (n0 + n1)
  shift <- stats::median(c(l0[is.finite(l0)], l1[is.finite(l1)]))
  e0 <- exp(l0 - shift)
  e1 <- exp(l1 - shift)
  r <- 1
  for (it in seq_len(5000)) {
    rOld <- r
    r <- mean(e0 / (s1 * e0 + s0 * r)) / mean(1 / (s1 * e1 + s0 * r))
    if (abs(log(r) - log(rOld)) < 1e-12) break
  }
  f0 <- e0 / (s1 * e0 + s0 * r)
  f1 <- 1 / (s1 * e1 + s0 * r)
  re2 <- stats::var(f0) / (Ess(f0) * mean(f0)^2) + stats::var(f1) / (Ess(f1) * mean(f1)^2)
  # Overlap (#107 review, R107-3): Kish ESS of the one-sided importance weights,
  # forward (draws of 0 weighted by q1/q0) and reverse (draws of 1 by q0/q1)
  Kish <- function(lw) {
    lw <- lw[is.finite(lw)]
    if (!length(lw)) return(0)
    w <- exp(lw - max(lw))
    sum(w)^2 / sum(w^2)
  }
  list(logBF = log(r) + shift, se = sqrt(re2), essF0 = Ess(f0), essF1 = Ess(f1),
       logBFfrom0 = LogMeanExp(l0), logBFfrom1 = -LogMeanExp(-l1),
       kishFwd = Kish(l0), kishRev = Kish(-l1), n0 = n0, n1 = n1,
       nInfinite = sum(!is.finite(c(l0, l1))))
}
SteppingStone <- function(ladder, logL) {
  K <- length(ladder) - 1L
  inc <- vapply(seq_len(K), function(k) {
    x <- (ladder[k + 1] - ladder[k]) * logL[[k]]
    w <- exp(x - max(x))
    c(LogMeanExp(x), stats::var(w) / (Ess(w) * mean(w)^2))
  }, numeric(2))
  inc[2, !is.finite(inc[2, ])] <- 0
  list(logR = sum(inc[1, ]), se = sqrt(sum(inc[2, ])))
}

root <- args[[2]]
stopifnot("combine: <run root> does not exist" = dir.exists(root))
# No output of an earlier run survives a stop, or a run with fewer edges
# (#103 review, R103-3)
outputs <- file.path(root, c("bayes-factors.csv", "model-probabilities.csv", "closure.txt",
                             "chains-used.csv", "bf-steps.csv", "small-squares.csv",
                             "logz-replicates.csv"))
unlink(outputs)
# Every cell with character-power chains of this variant must have a complete
# ladder, t = 0 to t = 1, before anything is combined.  The t = 1 rung is the
# cell's ordinary chains: without them under this root, the stepping-stone
# would estimate log Z(t_max) / Z(0) and report it as the marginal (#88)
LadderProblems <- function(ch) {
  pw <- unique(ch[ch$power != 1, c("beta", "gamma")])
  unlist(lapply(seq_len(nrow(pw)), function(i) {
    sel <- ch$beta == pw$beta[i] & ch$gamma == pw$gamma[i]
    ladder <- sort(unique(ch$power[sel]))
    missing <- c(if (ladder[1] != 0) "t = 0", if (ladder[length(ladder)] != 1) "t = 1")
    few <- length(ladder) < 3L
    if (!length(missing) && !few) return(NULL)
    sprintf("cell %s (mkv %s): power ladder %s %s", CellLabel(pw$beta[i], pw$gamma[i]), .cet$mkv,
            paste(vapply(ladder, FormatValue, ""), collapse = ", "),
            paste(c(if (length(missing)) paste("lacks", paste(missing, collapse = " and ")),
                    if (few) "has fewer than 3 rungs"), collapse = " and "))
  }))
}
chAll <- Chains(root)
problems <- LadderProblems(chAll[chAll$mkv == .cet$mkv, ])
if (length(problems)) {
  stop("combine: incomplete character-power ladder(s); no marginal is reported.\n  ",
       paste(problems, collapse = "\n  "),
       "\n  The t = 1 rung is the cell's chains at power 1 (production chains) under the same root.",
       call. = FALSE)
}
# Every expected chain (launch record <run root>/launch.csv, or the production
# default of 4 cells x 4 replicates; common.R, ExpectedChains()) must be present,
# and every expected power-1 chain must have a cross.csv, unless named in
# CET_BF_ALLOW_MISSING; a chain not in the record also stops combine.  Before,
# a chain without cross.csv was dropped from the bridges without a message (#101)
# Every chain used must also be complete (CET_BF_ALLOW_INCOMPLETE names
# exceptions; #103 review, R103-2)
leftOut <- CheckChainSet(root, chAll)
# A chain left out is left out everywhere: the ladders must still be complete
# without it (#103 review, R103-4)
problems <- LadderProblems(chAll[chAll$mkv == .cet$mkv & !chAll$label %in% leftOut, ])
if (length(problems)) {
  stop("combine: incomplete character-power ladder(s) once ", paste(leftOut, collapse = ", "),
       " (CET_BF_ALLOW_MISSING) are left out; no marginal is reported.\n  ",
       paste(problems, collapse = "\n  "), call. = FALSE)
}
# Bridge only chains of one Mkv variant: CET_MKV, default "pattern" (#74)
ch <- chAll[chAll$mkv == .cet$mkv & !chAll$label %in% leftOut &
              file.exists(file.path(chAll$dir, "cross.csv")), ]
cross <- lapply(ch$dir, function(d) utils::read.csv(file.path(d, "cross.csv"), check.names = FALSE))
names(cross) <- ch$label
# Refuse any cross.csv that did not pass eval's checks, or that predates them
# (no checkChar column) (#104; trilobite A2), at the stricter of CET_BF_TOL and
# the tolerance eval recorded (evalTol; #103 review, R103-2)
badCross <- vapply(cross, function(x) {
  cols <- intersect(c("check", "checkChar"), names(x))
  use <- min(tol, if (!is.null(x$evalTol)) x$evalTol[1] else tol)
  length(cols) < 2L || !all(is.finite(as.matrix(x[, cols]))) || !all(abs(as.matrix(x[, cols])) <= use)
}, TRUE)
if (any(badCross)) {
  stop("cross.csv fails eval's checks (|check| or |checkChar| > CET_BF_TOL = ", tol,
       " or the stricter evalTol it records, or no checkChar column) for: ", paste(ch$label[badCross], collapse = ", "),
       "; rerun eval on those chains", call. = FALSE)
}
# Refuse a cross.csv whose chain has changed since eval read it, or that does
# not record what eval read (#103 review, R103-2)
problems <- CrossProblems(ch, cross)
if (length(problems)) {
  stop("combine: cross.csv refused; no Bayes factor is reported.\n  ",
       paste(problems, collapse = "\n  "), call. = FALSE)
}
utils::write.csv(ChainsUsed(chAll, leftOut, cross), file.path(root, "chains-used.csv"), row.names = FALSE)
LogQ <- function(x, beta, gamma) {
  a <- paste0("aug_b", FormatValue(beta))
  g <- paste0("chr_g", FormatValue(gamma))
  # Name a missing column (e.g. a rung added after eval) rather than fail inside
  # BridgeTwo() (#103 review, R103-13; as the trilobite pipeline, #100)
  if (!all(c(a, g) %in% names(x))) {
    stop(sprintf("cross.csv has no column %s; rerun eval on every chain after adding a rung",
                 paste(setdiff(c(a, g), names(x)), collapse = " or ")), call. = FALSE)
  }
  # The prior at beta (prior_b<beta>, written by eval since the retired
  # CET_FBD_SCALE option; equal to logPrior under the mean-rate model (#116),
  # since the prior no longer depends on beta - but older cross.csv may lack it)
  pb <- paste0("prior_b", FormatValue(beta))
  x[[a]] + x[[g]] + if (pb %in% names(x)) x[[pb]] else x$logPrior
}
# Draws (rows of cross.csv) of the power-1 chains at model point p = (beta,
# gamma): every replicate, or replicate `rep` only; with `half` = 1 or 2, only
# the first or second half of each chain's draws
Draws <- function(p, rep = NULL, half = NULL) {
  sel <- ch$power == 1 & ch$beta == p[1] & ch$gamma == p[2] & (is.null(rep) | ch$rep %in% rep)
  xs <- cross[ch$label[sel]]
  if (!length(xs)) return(NULL)
  if (!is.null(half)) {
    xs <- lapply(xs, function(x) {
      m <- nrow(x) %/% 2L
      x[if (half == 1) seq_len(m) else seq.int(m + 1L, nrow(x)), , drop = FALSE]
    })
  }
  # Only the columns every chain has: a chain evaluated before a rung was
  # added lacks that rung's column, and LogQ() then names it (rbind() would
  # fail with "numbers of columns of arguments do not match")
  cols <- Reduce(intersect, lapply(xs, names))
  do.call(rbind, lapply(xs, function(x) x[, cols, drop = FALSE]))
}
# Bridge between model points A and B (beta, gamma), pooling replicates (or
# replicate `rep` only; and with `half` = 1 or 2, only the first or second
# half of each chain's draws, for the chain-half SE, R107-2)
Bridge <- function(a, b, rep = NULL, half = NULL) {
  xa <- Draws(a, rep, half)
  xb <- Draws(b, rep, half)
  if (is.null(xa) || is.null(xb)) return(NULL)
  BridgeTwo(LogQ(xa, b[1], b[2]) - LogQ(xa, a[1], a[2]),
            LogQ(xb, b[1], b[2]) - LogQ(xb, a[1], a[2]))
}
# An edge from a to b along beta (or gamma), through any ladder rungs present
Edge <- function(a, b) {
  along <- if (a[1] != b[1]) 1 else 2
  pts <- unique(ch[ch$power == 1, c("beta", "gamma")])
  other <- if (along == 1) pts$gamma == a[2] else pts$beta == a[1]
  v <- pts[other, along]
  v <- sort(unique(v[v >= min(a[along], b[along]) & v <= max(a[along], b[along])]))
  if (a[along] > b[along]) v <- rev(v)
  # The path must run from a to b: both end points need chains (#88)
  if (length(v) < 2L || v[1] != a[along] || v[length(v)] != b[along]) {
    cat(sprintf("Edge %s -> %s: no chains with cross.csv at %s; edge left out\n",
                CellLabel(a[1], a[2]), CellLabel(b[1], b[2]),
                paste(c(if (!length(v) || v[1] != a[along]) CellLabel(a[1], a[2]),
                        if (!length(v) || v[length(v)] != b[along]) CellLabel(b[1], b[2])),
                      collapse = " and ")))
    return(NULL)
  }
  P <- function(val) if (along == 1) c(val, a[2]) else c(a[1], val)
  steps <- lapply(seq_len(length(v) - 1L), function(k) Bridge(P(v[k]), P(v[k + 1])))
  if (any(vapply(steps, is.null, TRUE)) || !length(steps)) return(NULL)
  reps <- sort(unique(ch$rep))
  perRep <- vapply(reps, function(r) {
    s <- lapply(seq_len(length(v) - 1L), function(k) Bridge(P(v[k]), P(v[k + 1]), r))
    if (any(vapply(s, is.null, TRUE))) NA else sum(vapply(s, `[[`, 0, "logBF"))
  }, 0)
  # Chain-half units (replicate r, half h): the spread of the edge over these
  # 2 x reps units also sees slow mixing within chains (R107-2)
  perHalf <- unlist(lapply(reps, function(r) vapply(1:2, function(h) {
    s <- lapply(seq_len(length(v) - 1L), function(k) Bridge(P(v[k]), P(v[k + 1]), r, h))
    if (any(vapply(s, is.null, TRUE))) NA else sum(vapply(s, `[[`, 0, "logBF"))
  }, 0)))
  stepRows[[length(stepRows) + 1L]] <<- data.frame(
    edge = paste(CellLabel(a[1], a[2]), CellLabel(b[1], b[2])),
    from = vapply(seq_len(length(v) - 1L), function(k) CellLabel(P(v[k])[1], P(v[k])[2]), ""),
    to = vapply(seq_len(length(v) - 1L), function(k) CellLabel(P(v[k + 1])[1], P(v[k + 1])[2]), ""),
    logBF = vapply(steps, `[[`, 0, "logBF"), se = vapply(steps, `[[`, 0, "se"),
    kishFwd = vapply(steps, `[[`, 0, "kishFwd"), kishRev = vapply(steps, `[[`, 0, "kishRev"),
    n0 = vapply(steps, `[[`, 0, "n0"), n1 = vapply(steps, `[[`, 0, "n1"),
    isFwd = vapply(steps, `[[`, 0, "logBFfrom0"), isRev = vapply(steps, `[[`, 0, "logBFfrom1"),
    gap = vapply(steps, function(s) abs(s$logBFfrom0 - s$logBFfrom1), 0))
  data.frame(from = CellLabel(a[1], a[2]), to = CellLabel(b[1], b[2]), points = length(v),
             logBF = sum(vapply(steps, `[[`, 0, "logBF")),
             se = sqrt(sum(vapply(steps, `[[`, 0, "se")^2)),
             seReplicates = stats::sd(perRep, na.rm = TRUE) / sqrt(sum(is.finite(perRep))),
             seChainHalf = stats::sd(perHalf, na.rm = TRUE) / sqrt(sum(is.finite(perHalf))),
             minKish = min(vapply(steps, function(s) min(s$kishFwd, s$kishRev), 0)),
             # Summed one-sided importance estimates: a diagnostic bracket, not an interval
             isFwd = sum(vapply(steps, `[[`, 0, "logBFfrom0")),
             isRev = sum(vapply(steps, `[[`, 0, "logBFfrom1")),
             minEss = min(vapply(steps, function(s) min(s$essF0, s$essF1), 0)),
             maxOneSidedGap = max(vapply(steps, function(s) abs(s$logBFfrom0 - s$logBFfrom1), 0)),
             nInfinite = sum(vapply(steps, `[[`, 0, "nInfinite")),
             perReplicate = paste(format(perRep, digits = 5), collapse = " "))
}
stepRows <- list()
edges <- rbind(Edge(c(0, 0), c(1, 0)), Edge(c(0, 1), c(1, 1)),
               Edge(c(0, 0), c(0, 1)), Edge(c(1, 0), c(1, 1)))
if (length(stepRows)) {
  steps <- do.call(rbind, stepRows)
  cat("Bridge steps (Kish ESS of the one-sided importance weights; isFwd/isRev the one-sided estimates):\n")
  print(steps, row.names = FALSE, digits = 4)
  utils::write.csv(steps, file.path(root, "bf-steps.csv"), row.names = FALSE)
}
# Small squares (#107 review, R107-3/4): at consecutive gamma values present at
# both beta = 0 and 1, beta edge + gamma step at beta 1 - gamma step at beta 0 -
# next beta edge must be 0 up to error
gs <- intersect(unique(ch$gamma[ch$power == 1 & ch$beta == 0]),
                unique(ch$gamma[ch$power == 1 & ch$beta == 1]))
gs <- sort(gs)
if (length(gs) > 2L) {
  be <- lapply(gs, function(g) Bridge(c(0, g), c(1, g)))
  sq <- do.call(rbind, lapply(seq_len(length(gs) - 1L), function(k) {
    s0 <- Bridge(c(0, gs[k]), c(0, gs[k + 1])); s1 <- Bridge(c(1, gs[k]), c(1, gs[k + 1]))
    parts <- list(be[[k]], s1, s0, be[[k + 1]])
    if (any(vapply(parts, is.null, TRUE))) return(NULL)
    cl <- be[[k]]$logBF + s1$logBF - s0$logBF - be[[k + 1]]$logBF
    se <- sqrt(sum(vapply(parts, `[[`, 0, "se")^2))
    data.frame(gammaFrom = gs[k], gammaTo = gs[k + 1], betaEdgeFrom = be[[k]]$logBF,
               closure = cl, se = se, withinThreeSe = abs(cl) <= 3 * se)
  }))
  if (!is.null(sq)) {
    cat("Small-square closures (gamma steps at beta 0 and 1, beta edges at each gamma):\n")
    print(sq, row.names = FALSE, digits = 4)
    utils::write.csv(sq, file.path(root, "small-squares.csv"), row.names = FALSE)
  }
}
if (is.null(edges)) {
  cat("No bridge edge has chains with cross.csv at both ends\n")
} else {
  print(edges, row.names = FALSE)
  utils::write.csv(edges, file.path(root, "bayes-factors.csv"), row.names = FALSE)
}
if (!is.null(edges) && nrow(edges) == 4) {
  e <- setNames(edges$logBF, paste(edges$from, edges$to))
  se <- edges$se
  closure <- e[["b0g0 b1g0"]] + e[["b1g0 b1g1"]] - e[["b0g0 b0g1"]] - e[["b0g1 b1g1"]]
  cat(sprintf("Square closure: %.3f nats (SE %.3f)\n", closure, sqrt(sum(se^2))))
  # The two gamma edges enter with opposite signs, so a bias common to both
  # cancels: closure cannot detect it (#107 review, R107-4)
  cat("  (the closure is blind to a bias common to both gamma edges; see bf-steps.csv for overlap)\n")
  # Nor can it see an error in one cell's log Z, which enters two edges with
  # opposite signs (#68, #159)
  cat("  (it is also blind to an error in any one cell's log Z; see the replicate spread below)\n")
  # log Z relative to (0,0); (1,1) as the mean of its two paths
  logZ <- c(b0g0 = 0, b1g0 = e[["b0g0 b1g0"]], b0g1 = e[["b0g0 b0g1"]],
            b1g1 = mean(c(e[["b0g0 b1g0"]] + e[["b1g0 b1g1"]], e[["b0g0 b0g1"]] + e[["b0g1 b1g1"]])))
  prob <- exp(logZ - LogSumExp(logZ))
  res <- data.frame(cell = names(logZ), logZ = logZ, posteriorProbability = prob)
  print(res, row.names = FALSE)
  utils::write.csv(res, file.path(root, "model-probabilities.csv"), row.names = FALSE)
  writeLines(sprintf("closure %.4f se %.4f", closure, sqrt(sum(se^2))), file.path(root, "closure.txt"))
}
# Replicate spread of each cell's log Z (#159; ported from the penguin
# pipeline, #68).  The closure above cannot detect an error in one cell: its
# log Z enters two edges with opposite signs.  So for
# each of the four cells c and each neighbour n (the nearest point with chains
# along beta and along gamma: the next cell, or a ladder rung), bridge
# replicate r of c alone against the pooled chains of n.  Each gives
# log Z_c - log Z_n from one chain of c; over r these share the draws of n, so
# their spread is that of the cell's own replicates.  Chains that sample one
# posterior agree within their SEs.  An error common to every replicate of a
# cell stays invisible.
ReplicateSpread <- function() {
  pts <- unique(ch[ch$power == 1, c("beta", "gamma")])
  rows <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- c(cells$beta[i], cells$gamma[i])
    reps <- sort(unique(ch$rep[ch$power == 1 & ch$beta == cell[1] & ch$gamma == cell[2]]))
    if (length(reps) < 2L) next
    for (along in 1:2) {
      v <- pts[pts[[3L - along]] == cell[3L - along] & pts[[along]] != cell[along], along]
      if (!length(v)) next
      nbr <- cell
      nbr[along] <- v[which.min(abs(v - cell[along]))]
      xn <- Draws(nbr)
      L <- function(x) LogQ(x, cell[1], cell[2]) - LogQ(x, nbr[1], nbr[2])
      One <- function(rep = NULL) BridgeTwo(L(xn), L(Draws(cell, rep)))
      pooled <- One()$logBF
      per <- lapply(reps, One)
      rows[[length(rows) + 1L]] <- data.frame(
        cell = CellLabel(cell[1], cell[2]), neighbour = CellLabel(nbr[1], nbr[2]), rep = reps,
        logZ = vapply(per, `[[`, 0, "logBF"), se = vapply(per, `[[`, 0, "se"), pooled = pooled,
        deviation = vapply(per, `[[`, 0, "logBF") - pooled)
    }
  }
  if (length(rows)) do.call(rbind, rows)
}
spread <- ReplicateSpread()
if (!is.null(spread)) {
  byPair <- split(spread, factor(paste(spread$cell, spread$neighbour),
                                 unique(paste(spread$cell, spread$neighbour))))
  cat("Replicate spread of each cell's log Z (one replicate of the cell against the pooled\n",
      "chains of the neighbour; logZ = log Z(cell) - log Z(neighbour), in nats):\n", sep = "")
  print(do.call(rbind, lapply(byPair, function(x) {
    data.frame(cell = x$cell[1], neighbour = x$neighbour[1], reps = nrow(x), pooled = x$pooled[1],
               sd = stats::sd(x$logZ), range = diff(range(x$logZ)), maxSe = max(x$se),
               perReplicate = paste(format(x$logZ, digits = 5), collapse = " "))
  })), row.names = FALSE, digits = 4)
  cat("  (replicates of a cell that sample one posterior agree within their SEs; an error common\n",
      "   to all replicates of a cell is invisible here too)\n", sep = "")
  utils::write.csv(spread, file.path(root, "logz-replicates.csv"), row.names = FALSE)
}
# Character-power stepping-stone per cell, if power chains exist.  Only chains
# of the Mkv variant CET_MKV (default "pattern"), as for the bridges above:
# pooling the charLL of chains of two variants mixes two targets (#75).
# Ladders were checked to run from t = 0 to t = 1 at the start of combine.
ch <- chAll[chAll$mkv == .cet$mkv & !chAll$label %in% leftOut, ]
pw <- unique(ch[ch$power != 1, c("beta", "gamma")])
for (i in seq_len(nrow(pw))) {
  sel <- ch$beta == pw$beta[i] & ch$gamma == pw$gamma[i]
  ladder <- sort(unique(ch$power[sel]))
  stopifnot(ladder[1] == 0, ladder[length(ladder)] == 1, length(ladder) >= 3L)
  logL <- lapply(ladder, function(t) {
    unlist(lapply(ch$dir[sel & ch$power == t], function(d) {
      s <- LoadSamples(d)
      s$samples$charLL[s$keep]
    }))
  })
  ss <- SteppingStone(ladder, logL)
  cat(sprintf("%s (mkv %s): log p(characters | tip ages) = %.3f (SE %.3f), %d rungs, %d chains\n",
              CellLabel(pw$beta[i], pw$gamma[i]), .cet$mkv, ss$logR, ss$se, length(ladder),
              sum(sel)))
}
