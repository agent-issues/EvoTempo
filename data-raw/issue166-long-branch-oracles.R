# Rungs 4 and 7 and the TreeLikelihood(character = ) oracles after #90 (#166).
#
# #90 (PR #157) renormalises D within a branch, and #164 extends that to a D
# that dips below the floor and recovers.  Both change TreeLikelihood() only
# on a branch along which max D falls below min(atol / rtol, 1e-2).
#
#   Rscript data-raw/issue166-long-branch-oracles.R inputs <library> <out.rds>
#     TreeLikelihood() (both engines, default tolerances) where rungs 4, 4b and
#     7 use it: on the rung-4 and rung-4b fixtures (data-raw/rung4-results,
#     data-raw/rung5-results) at 40 posterior draws each, and on 24 rung-7
#     trees (data-raw/rung7-power.R's Simulate(), seeds 70000 + g) at the
#     true parameters, four prior draws and the prior's +4 sd corner, under
#     cells (1, 0) and (1, 1).  Run once with a build
#     from before #157 and once with this branch; `compare` reports the largest
#     difference.  This checks the rungs' inputs; it does not rerun their chains.
#   Rscript data-raw/issue166-long-branch-oracles.R compare <before.rds> <after.rds>
#   Rscript data-raw/issue166-long-branch-oracles.R oracles <library> [nDraw]
#     Character oracles on a long-branch tree (three 270-300-unit branches,
#     D decaying by ~e^-60), where #90 mattered
#     (crown start, extant conditioning, as rung 4b's fixture)
#     1. beta = 0, gamma = 0: TreeLikelihood(character = ) must equal
#        FBDTreeLikelihood() + MkLikelihood() on clock lengths rate x duration
#        (the joint generator factorises);
#     2. beta = 1, gamma = 1: rung 4b's importance-sampling identity
#        (data-raw/rung4b-likelihood-check.R): FFBS stochastic maps from the
#        slice (eigendecomposition) machinery, weighted by exact / frozen
#        times the Mk likelihood, against TreeLikelihood(character = ), which
#        integrates the ODE.  The two share no solver.
#     Environment variable SCALE multiplies the tree's branch lengths
#     (SCALE=0.01: a short-branch control).  Results are on #166.
setTimeLimit(elapsed = 3000, transient = FALSE)
args <- commandArgs(trailingOnly = TRUE)
mode <- args[[1]]

if (mode == "compare") {
  a <- readRDS(args[[2]])
  b <- readRDS(args[[3]])
  for (n in names(a)) {
    d <- abs(a[[n]] - b[[n]])
    cat(sprintf("%-10s %4d values, identical %4d, max |difference| %.3g\n", n,
                length(d), sum(a[[n]] == b[[n]]), max(d)))
  }
  quit(save = "no")
}

lib <- args[[2]]
.libPaths(c(lib, .libPaths()))
suppressMessages(library(EvoTempo, lib.loc = lib))
ns <- asNamespace("EvoTempo")
Both <- function(...) {
  c(cpp = TreeLikelihood(..., engine = "cpp"), R = TreeLikelihood(..., engine = "R"))
}

if (mode == "inputs") {
  out <- list()
  Draws <- function(r, n = 40) {
    keep <- c("lambda", "mu", "psi", "theta", "s")
    s <- do.call(rbind, lapply(r$chains, function(ch) ch$samples[keep]))
    set.seed(166)
    s[sample(nrow(s), n), , drop = FALSE]
  }
  # Fixtures saved before #116 carry no location: as rung4b-theta-identity.R
  Located <- function(r) {
    if (is.null(r$model$location)) {
      r$model$location <- "mean"
      r$model$scheme <- "sqra"
    }
    r
  }
  r4 <- Located(readRDS("data-raw/rung4-results/rung4.rds"))
  d4 <- Draws(r4)
  out$rung4 <- unlist(lapply(seq_len(nrow(d4)), function(i) {
    Both(r4$tt, as.list(d4[i, c("lambda", "mu", "psi", "theta", "s")]), r4$model)
  }))
  r4b <- Located(readRDS("data-raw/rung5-results/rung4b.rds"))
  d4b <- Draws(r4b)
  out$rung4b <- unlist(lapply(seq_len(nrow(d4b)), function(i) {
    par <- c(as.list(d4b[i, c("lambda", "mu", "psi", "theta", "s")]),
             rate = r4b$truth$rate)
    Both(r4b$tt, par, r4b$model, character = r4b$character)
  }))
  # Rung 7: its definitions, without its run-time dispatch (the last
  # top-level `if` on `args`)
  Sys.setenv(EVOTEMPO_POWER_OUT = file.path(tempdir(), "rung7"))
  exprs <- parse("data-raw/rung7-power.R")
  local({
    args <- character(0)
    for (e in exprs) {
      if (is.call(e) && identical(e[[1]], as.name("if")) &&
          any(grepl("args", deparse(e[[2]])))) next
      eval(e)
    }
    # Trees 1-16 (every cell, psi level and size once) and the eight large
    # trees with the highest true lambda + mu + psi (fastest decay of D)
    runs <- utils::read.csv("data-raw/rung7-results/rung7-runs.csv")
    runs <- unique(runs[runs$size == "large", c("tree", "lambda", "mu", "psi")])
    fast <- runs$tree[order(-(runs$lambda + runs$mu + runs$psi))][1:8]
    out$rung7 <<- unlist(lapply(union(1:16, fast), function(g) {
      cell <- (g - 1L) %% 4L + 1L
      combo <- combos[((g - 1L) %/% 4L) %% nrow(combos) + 1L, ]
      meanlog <- Meanlog(combo$psi)
      set.seed(70000L + g)
      sim <- Simulate(cell, meanlog, sizeLevels[[combo$size]])
      # The truth, four prior draws, and the prior's corner at +4 sdlog in
      # every parameter (MarginalMCMC() draws range over the truncated prior)
      set.seed(166L + g)
      pars <- c(list(sim$truth), replicate(4, PriorDraw(meanlog), simplify = FALSE),
                list(as.list(exp(meanlog + zTrunc * sdlog[names(meanlog)]))))
      unlist(lapply(pars, function(par) {
        c(Both(sim$tt, par, Model(1, 0)),
          Both(sim$tt, par, Model(1, 1), character = sim$chars[, 1]))
      }))
    }))
  })
  saveRDS(out, args[[3]])
  cat("inputs:", vapply(out, length, 0), "\n")
  quit(save = "no")
}

stopifnot(mode == "oracles")
nDraw <- if (length(args) > 2) as.integer(args[[3]]) else 2500L
Phylo <- function(edge, len, labels) {
  structure(list(edge = edge, edge.length = len, tip.label = labels,
                 Nnode = nrow(edge) / 2), class = "phylo")
}
# Crown tree of height 310 with three branches of 270-300 units (D decays by
# ~e^-60 along them): ((a, c), (b, d)); a, b fossils at ages 30 and 20
long <- TempoTree(Phylo(rbind(c(5, 6), c(6, 1), c(6, 2), c(5, 7), c(7, 3), c(7, 4)),
                        c(10, 270, 300, 280, 10, 30) * as.numeric(Sys.getenv("SCALE", "1")), c("a", "c", "b", "d")),
                  tipType = c("fossil", "extant", "fossil", "extant"))
character <- c(0, 1, 1, 0)
dur <- long$age[long$parent] - long$age
dur[is.na(dur)] <- 0

# 1. beta = 0, gamma = 0: factorisation
res1 <- do.call(rbind, lapply(c(0.02, 0.1), function(rate) {
  par <- list(lambda = 0.2, mu = 0.15, psi = 0.05, theta = 0.1, s = 0.5, rate = rate)
  model <- DCETModel(nBin = 11, zRange = c(-3, 3), beta = 0, gamma = 0, rho = 0.5,
                     condition = "extant", start = "root")
  exact <- FBDTreeLikelihood(long, 0.2, 0.15, 0.05, 0.5, condition = "extant",
                             start = "root") +
    MkLikelihood(long, matrix(character), rate * dur)
  got <- Both(long, par, model, character = character)
  data.frame(rate = rate, exact = exact, cppMinusExact = got[["cpp"]] - exact,
             RMinusExact = got[["R"]] - exact)
}))
print(res1, digits = 10)

# 2. beta = 1, gamma = 1: importance-sampling identity (rung 4b)
model <- DCETModel(nBin = 11, zRange = c(-3, 3), beta = 1, gamma = 1, rho = 0.5,
                   condition = "extant", start = "root")
grid <- data.frame(lambda = c(0.2, 0.3, 0.2), mu = c(0.15, 0.15, 0.1),
                   psi = c(0.05, 0.05, 0.1))
res2 <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  par <- list(lambda = grid$lambda[i], mu = grid$mu[i], psi = grid$psi[i],
              theta = 0.1, s = 0.5, rate = 0.05)
  exact <- Both(long, par, model, character = character)
  tight <- TreeLikelihood(long, par, model, character = character, atol = 1e-40)
  set <- ns$.AddSlices(long, ns$.Precompute(long, par, model), 20)
  msg <- ns$.Messages(long, set)
  frozen <- ns$.FrozenLikelihood(long, set, msg)
  set.seed(i)
  lw <- vapply(seq_len(nDraw), function(k) {
    d <- ns$.SampleTree(long, set, msg)
    ns$.LogWeight(long, set, msg, d$paths, ns$.PathNodes(long)) +
      MkLikelihood(long, matrix(character),
                   ns$.CharacterLengths(long, set$grid$x, d$paths, par$rate,
                                        model$gamma))
  }, 0)
  m <- max(lw)
  w <- exp(lw - m)
  is <- frozen + m + log(mean(w))
  se <- sd(w) / mean(w) / sqrt(length(w))
  data.frame(grid[i, ], tight = tight, cppMinusTight = exact[["cpp"]] - tight,
             RMinusTight = exact[["R"]] - tight, is = is, se = se,
             z = (is - tight) / se, essFrac = mean(w)^2 / mean(w^2))
}))
print(res2, digits = 10)
