# Helpers of ml-summary.R that are tested from the source tree
# (tests/testthat/test-PenguinMlHelpers.R; review of #111).

# Standard error of a CET ladder's pooled log Z (R111-1).  The replicate is the
# unit: the spread of the per-replicate stepping-stone estimates already
# contains their within-chain noise, so the SE is sd / sqrt(n), floored at the
# pooled estimator's own SE (as Edge() and bayes-factors.R take
# max(se, seReplicates)).  With one replicate the spread is unavailable and the
# estimator SE is returned (R111-9).
CetPooledSe <- function(sePooled, perRep) {
  perRep <- perRep[is.finite(perRep)]
  n <- length(perRep)
  if (n < 2L) return(sePooled)
  max(sePooled, stats::sd(perRep) / sqrt(n))
}

# A proportion pooled over runs, weighted by their sample counts n, with the SE
# of that weighted mean from the between-run spread (R111-8).  With equal
# weights the SE is sd(p) / sqrt(m).
PoolProportion <- function(p, n) {
  w <- n / sum(n)
  m <- length(p)
  pBar <- sum(w * p)
  se <- if (m < 2L) NA_real_ else sqrt(m / (m - 1) * sum(w^2 * (p - pBar)^2))
  c(p = pBar, se = se)
}

# Problems with a cell's CET ladder (R111-3).  `chains`: one row per chain
# directory with columns cell, power, rep, exists (FALSE for a dangling link)
# and complete (progress.txt ends with "complete").  `powers`: the expected
# powers t < 1.  Returns a character vector, empty if the ladder is whole:
# every replicate has every power, the t = 1 rung (production chains) is
# present, and every chain exists and is complete.
CetLadderProblems <- function(chains, powers) {
  out <- character()
  bad <- chains[!chains$exists, ]
  if (nrow(bad)) out <- c(out, sprintf("%s rep %d power %g: dangling link or missing directory",
                                       bad$cell, bad$rep, bad$power))
  inc <- chains[chains$exists & !chains$complete, ]
  if (nrow(inc)) out <- c(out, sprintf("%s rep %d power %g: chain not complete",
                                       inc$cell, inc$rep, inc$power))
  for (cell in unique(chains$cell)) {
    sel <- chains[chains$cell == cell & chains$exists, ]
    if (!any(sel$power == 1)) {
      out <- c(out, sprintf("%s: no t = 1 rung (production chains; ml-root.sh)", cell))
    }
    for (r in sort(unique(sel$rep[sel$power != 1]))) {
      have <- sel$power[sel$rep == r & sel$power != 1]
      missing <- setdiff(signif(powers, 12), signif(have, 12))
      if (length(missing)) out <- c(out, sprintf("%s rep %d: %d of %d powers missing", cell, r,
                                                 length(missing), length(powers)))
    }
  }
  out
}

# Every second power of the schedule plus t = 1, by position in the schedule
# rather than in the powers present, so a missing power cannot drop t = 1
# from the even sub-ladder (R111-3).
EvenPowers <- function(pw, powers) {
  j <- match(signif(pw, 12), signif(powers, 12))
  pw == 1 | (!is.na(j) & j %% 2L == 1L)
}

# Sampled ancestor at the root (#175).  Builds of EvoTempo before #170 sampled
# the FBD model conditioned on A = {no sampled ancestor at the root}; builds
# from #170 on sample the full model, as RevBayes does.  run-chain.R records
# which in the checkpoint (`rootSA`, from RootSAAllowed() below).
# Checkpoints written before #175 record nothing, and nor does a chain run with
# an older run-chain.R under a build from #170 on, so a missing field is not
# evidence of either model: the chain's own trees decide (below).

# RootSAAllowed(): whether the installed EvoTempo samples a sampled ancestor at
# the root.  The package version does not mark the change (#170), so it is
# probed: the samplers' own checks, .ForModel() and .NoRootAncestor(), on a
# one-fossil tree below an origin.
RootSAAllowed <- function() {
  ns <- asNamespace("EvoTempo")
  for (f in c(".ForModel", ".NoRootAncestor")) {
    if (!exists(f, ns, inherits = FALSE)) {
      stop("RootSAAllowed(): EvoTempo has no ", f, "; update the probe", call. = FALSE)
    }
  }
  phy <- structure(list(edge = rbind(c(3L, 1L), c(3L, 2L)), edge.length = c(0, 1),
                        tip.label = c("f", "a"), Nnode = 1L, root.edge = 1), class = "phylo")
  tt <- EvoTempo::TempoTree(phy)
  if (!isTRUE(tt$sampled[tt$root - tt$nTip])) {
    stop("RootSAAllowed(): the probe tree has no sampled ancestor at the root", call. = FALSE)
  }
  model <- EvoTempo::DCETModel(nBin = 3, start = "origin")
  # Before #170 both checks stopped on such a tree, saying "The samplers do not
  # support a sampled ancestor at the root"; any other error is not the answer
  tryCatch({
    get(".NoRootAncestor", ns)(get(".ForModel", ns)(tt, model))
    TRUE
  }, error = function(e) {
    if (!grepl("sampled ancestor at the root", conditionMessage(e), fixed = TRUE)) stop(e)
    FALSE
  })
}

# TreeRootSA(): whether a tree (sampled ancestors as zero-length tips) has a
# sampled ancestor at the root, i.e. a zero-length tip whose parent is the root.
TreeRootSA <- function(tr, tol = 1e-8) {
  nTip <- length(tr$tip.label)
  tipEdge <- match(seq_len(nTip), tr$edge[, 2])
  any(tr$edge.length[tipEdge] < tol & tr$edge[tipEdge, 1] == nTip + 1L)
}

# TreeZeroTips(): number of zero-length tips (sampled ancestors, as written).
TreeZeroTips <- function(tr, tol = 1e-8) {
  nTip <- length(tr$tip.label)
  sum(tr$edge.length[match(seq_len(nTip), tr$edge[, 2])] < tol)
}

# ChainRootSADraws(): trees written by the chain in `dir` (seg*_trees.nwk), and
# how many of them have a sampled ancestor at the root.  Trees are written to 6
# decimals, so a fossil tip on a branch shorter than 5e-7 is written as length
# 0 (#177 review, D2).  A tree counts only if its number of zero-length tips
# equals the sample's nAncestor (seg*_samples.csv, row for row); a tree where
# they differ has a rounded branch and is not counted.  A segment without a
# matching samples file counts its trees unchecked, and says so.
ChainRootSADraws <- function(dir) {
  f <- sort(Sys.glob(file.path(dir, "seg*_trees.nwk")))
  n <- 0
  rootSA <- 0
  for (tf in f) {
    nwk <- readLines(tf)
    nwk <- nwk[nzchar(nwk)]
    if (!length(nwk)) next
    tr <- ape::read.tree(text = nwk)
    if (inherits(tr, "phylo")) tr <- list(tr)
    root <- vapply(tr, TreeRootSA, NA)
    sf <- sub("_trees\\.nwk$", "_samples.csv", tf)
    nAnc <- if (file.exists(sf)) utils::read.csv(sf)[["nAncestor"]]
    if (length(nAnc) == length(tr)) {
      root <- root & vapply(tr, TreeZeroTips, 0) == nAnc
    } else if (any(root)) {
      message(basename(dir), "/", basename(tf), ": no samples to check zero-length tips against; ",
              "trees counted unchecked")
    }
    n <- n + length(tr)
    rootSA <- rootSA + sum(root)
  }
  c(n = n, rootSA = rootSA)
}

# ChainRootSA(): TRUE if the checkpoint in `dir` records the full model, FALSE
# if it records the restricted one, NA if it records neither (no checkpoint, or
# one without the field).
ChainRootSA <- function(dir) {
  f <- file.path(dir, "checkpoint.rds")
  if (!file.exists(f)) return(NA)
  x <- readRDS(f)[["rootSA"]]
  if (is.null(x)) NA else isTRUE(x)
}

# CetRestricted(): whether the CET chains in `dirs` sampled the restricted
# model (TRUE) or the full one (FALSE); NA for no chains.  For a chain that
# records no model, `override` ("restricted" or "full") decides if given;
# otherwise its trees do: any tree with a sampled ancestor at the root means
# the full model, none means the restricted model (a full-model chain that
# never visits the state in all its draws puts no posterior mass there, so the
# two models then agree).  That inference needs many draws: a full-model chain
# with few trees may show none and be judged restricted.  Stops if the chains did not all sample one model,
# if a chain taken as restricted has a tree with the state, or if the override
# contradicts a recorded model.  With `inferRestricted = FALSE` (trilobites,
# whose posterior puts almost no mass on the state, so that trees cannot tell
# the models apart) an unrecorded chain without such a tree needs the override.
# `draws` is ChainRootSADraws (replaceable in tests).
CetRestricted <- function(dirs, override = "", draws = ChainRootSADraws, inferRestricted = TRUE) {
  if (!length(dirs)) return(NA)
  if (nzchar(override) && !override %in% c("restricted", "full")) {
    stop("The CET model override must be \"restricted\" or \"full\", not \"", override, "\"",
         call. = FALSE)
  }
  full <- vapply(dirs, ChainRootSA, NA)
  if (nzchar(override) && any(!is.na(full) & full != (override == "full"))) {
    stop("The override (", override, ") contradicts the model recorded in: ",
         paste(basename(dirs[!is.na(full) & full != (override == "full")]), collapse = ", "),
         call. = FALSE)
  }
  d <- vapply(dirs, function(x) draws(x)[["rootSA"]], 0)
  unrecorded <- is.na(full)
  if (any(unrecorded)) {
    if (!nzchar(override) && !inferRestricted && any(d[unrecorded] == 0)) {
      stop("No record of the CET model (#175), and no tree with a sampled ancestor at the root, ",
           "in: ", paste(basename(dirs[unrecorded & d == 0]), collapse = ", "),
           "; set the override to \"restricted\" or \"full\"", call. = FALSE)
    }
    full[unrecorded] <- if (nzchar(override)) override == "full" else d[unrecorded] > 0
    message("CET model not recorded (#175) for ", sum(unrecorded), " chain(s); ",
            if (nzchar(override)) paste0("taken as ", override, " (override)") else
              "decided from their trees")
  }
  bad <- !full & d > 0
  if (any(bad)) {
    stop("CET chain(s) taken as the model without a sampled ancestor at the root have trees ",
         "with one: ", paste(sprintf("%s (%d)", basename(dirs[bad]), d[bad]), collapse = ", "),
         call. = FALSE)
  }
  if (length(unique(full)) > 1L) {
    stop("CET chains mix the model without a sampled ancestor at the root (builds before ",
         "#170) and the full model: ", paste(basename(dirs[!full]), collapse = ", "),
         " against ", paste(basename(dirs[full]), collapse = ", "), call. = FALSE)
  }
  !full[[1]]
}

# Character model (#47).  run-chain.R records it in the checkpoint
# (`charModel`, CharModelTag() in common.R); chains from before #47 record none
# and had ambiguous cells as unknown and no rate variation among characters.
# The chain labels do not tell the two apart.
CharModelOf <- function(ckp) {
  if (is.null(ckp$charModel)) {
    "Mk, ambiguous cells unknown, equal rates (unrecorded, before #47)"
  } else {
    ckp$charModel
  }
}
# Problem line (naming the chains) if the chains in `dirs` do not share one
# character model; a directory without a checkpoint is not judged
CharModelProblems <- function(dirs) {
  files <- file.path(dirs, "checkpoint.rds")
  files <- files[file.exists(files)]
  model <- vapply(files, function(f) CharModelOf(readRDS(f)), "")
  if (length(unique(model)) < 2L) return(NULL)
  byModel <- split(basename(dirname(files)), model)
  paste("the chains do not share one character model:",
        paste0(vapply(byModel, paste, "", collapse = ", "), " under '", names(byModel), "'",
               collapse = "; "))
}
