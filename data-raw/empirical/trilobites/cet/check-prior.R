#!/usr/bin/env Rscript
# Prior-only check for trilobite joint FBD prior + block moves.  Target is
# the same subtree-only setup as the Hymenoptera check: no characters, theta
# and s fixed, (lambda, mu, psi) free.  Oracle: random-walk Metropolis
# directly on u = (log d, logit turnover, logit sampling), likelihood =
# TreeLikelihood(T) (paths integrated out).  CET: TempoMCMC() with the
# joint-prior pipeline (FbdConditional, ShiftJoint, LogPriorJoint,
# FbdBlockMoves) and the engine's default moves.  Negative control:
# JointFbdLogPrior stripped of its Jacobian (keeps dlnorm(d) term only).
#   Rscript trilobites/cet/check-prior.R <out dir> [cores]
# Compare: z = (CET_stat - oracle_stat) / sqrt(MCSE_CET^2 + MCSE_oracle^2);
# CET must have |z| < 3.5, control must have some |z| >= 3.5.
suppressPackageStartupMessages({
  .libPaths(c("/nobackup/pjjg18/evotempo-trilobite-topo/lib",
              "/nobackup/pjjg18/evotempo-trilobite-prod/lib-4678b96",
              "/nobackup/pjjg18/mkp-study/lib", .libPaths()))
  library(EvoTempo); library(ape)
})
source("data-raw/empirical/trilobites/cet/common.R")
args <- commandArgs(trailingOnly = TRUE)
outDir <- args[[1]]
cores <- if (length(args) >= 2) as.integer(args[[2]]) else 1L
dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
nChain <- as.integer(Sys.getenv("CET_PC_CHAINS", "4"))
nIterCet <- as.integer(Sys.getenv("CET_PC_NITER", "4000"))
nIterOracle <- as.integer(Sys.getenv("CET_PC_ORACLE", "8000"))
burnFrac <- 0.2

# ---- Target: 11-tip subtree of the trilobite start tree, all fossils ----
dat <- LoadTrilobites()
ingroupTax <- dat$tree$tipLabel[dat$ingroup]
outgroupTax <- setdiff(dat$tree$tipLabel, ingroupTax)
# Keep all 3 outgroup tips + 8 ingroup tips for an 11-tip tree with
# ingroup-monophyletic constraint that bites (3 outgroup ones).
set.seed(314159)
keep <- c(outgroupTax, sample(ingroupTax, 8))
nwk <- TempoNewick(dat$tree)
sub <- drop.tip(read.tree(text = nwk), setdiff(dat$tree$tipLabel, keep))
# Build TempoTree for subtree: all-fossil, point ages
info <- read.csv(file.path(triDir, "trilobites_tips.csv"))
m <- info[match(sub$tip.label, info$taxon), ]
stopifnot(!anyNA(m$taxon))
# ages in Myr before windowEnd
tipAge <- m$min_age - windowEnd
depth <- node.depth.edgelength(sub)
desc <- prop.part(sub)
age <- c(tipAge, vapply(seq_len(sub$Nnode), function(i) {
  d <- desc[[i]]; mean(tipAge[d] + depth[d] - depth[Ntip(sub) + i])
}, 0))
len <- numeric(Ntip(sub) + sub$Nnode); len[sub$edge[,2]] <- sub$edge.length
parent <- integer(Ntip(sub) + sub$Nnode); parent[sub$edge[,2]] <- sub$edge[,1]
tipType <- ifelse(len[seq_len(Ntip(sub))] < 1e-9, "ancestor", "fossil")
tt <- TempoTree(sub, ages = age, tipType = tipType, ranges = cbind(tipAge, tipAge))
cat(sprintf("subtree nTip=%d; root %.3f Myr\n", tt$nTip, max(tt$age)))

MakeModel <- function(beta, gamma = 0) {
  DCETModel(nBin = 16, zRange = c(-3, 3), beta = beta, gamma = gamma,
            rho = 0, condition = "survival", start = "origin")
}
fixed <- list(theta = 0.05, s = 0.5, rate = 0.02, alpha = 1)

FromU <- function(u) {
  d <- exp(u[1]); r <- stats::plogis(u[2]); sp <- stats::plogis(u[3])
  lambda <- d / (1 - r); mu <- r * lambda
  list(lambda = lambda, mu = mu, psi = sp * mu / (1 - sp))
}
Derived <- function(lambda, mu, psi) {
  data.frame(logD = log(lambda - mu),
             logitTurnover = log(mu) - log(lambda - mu),
             logitSampling = log(psi) - log(mu),
             logLambda = log(lambda))
}
TriFbdUPrior <- function(u) FbdUPriorTri(u)
# TreeLikelihood() reports a failed stiff solve as a plain error: only that
# one is a zero likelihood; any other error stops
SolverFailed <- function(e) {
  if (!identical(conditionMessage(e), EvoTempo:::.kSolverFailed)) stop(e)
  -Inf
}

Oracle <- function(beta, seed) {
  set.seed(seed)
  m <- MakeModel(beta)
  LogPost <- function(u) {
    prior <- TriFbdUPrior(u)
    if (!is.finite(prior)) return(-Inf)
    par <- c(FromU(u), fixed)
    ll <- tryCatch(TreeLikelihood(tt, par, m), error = SolverFailed)
    prior + ll
  }
  u <- c(log(0.05), 0, 0)
  lp <- LogPost(u)
  S <- diag(c(0.3, 0.5, 0.5)^2)
  out <- matrix(NA_real_, nIterOracle, 3)
  acc <- 0
  for (i in seq_len(nIterOracle)) {
    prop <- u + drop(t(chol(S)) %*% stats::rnorm(3))
    lq <- LogPost(prop)
    if (is.finite(lq) && log(stats::runif(1)) < lq - lp) {
      u <- prop; lp <- lq; acc <- acc + 1
    }
    out[i, ] <- u
    if (i <= burnFrac * nIterOracle && i %% 500 == 0 && i >= 1000) {
      S <- 2.38^2 / 3 * stats::cov(out[(i %/% 2):i, ]) + diag(1e-6, 3)
    }
  }
  keepI <- seq_len(nIterOracle) > burnFrac * nIterOracle
  p <- lapply(seq_len(sum(keepI)), function(i) FromU(out[keepI, ][i, ]))
  res <- Derived(vapply(p, `[[`, 0, "lambda"), vapply(p, `[[`, 0, "mu"), vapply(p, `[[`, 0, "psi"))
  attr(res, "acceptance") <- acc / nIterOracle
  res
}
Cet <- function(beta, seed, control = FALSE, breakUprior = FALSE) {
  set.seed(seed)
  if (control) {
    # Negative control (R142-1): JointFbdLogPrior without its Jacobian terms
    assign("JointFbdLogPrior", function(lambda, mu, psi, meanlog = -3.5, sdlog = 1.5) {
      if (!(lambda > mu && mu > 0 && psi > 0)) return(-Inf)
      stats::dlnorm(lambda - mu, meanlog, sdlog, log = TRUE)
    }, envir = globalenv())
  }
  if (breakUprior) {
    # Negative control (R142-2): break the block-move target FbdUPriorTri by
    # dropping the u[1] Jacobian term (the log|d-exp(u1)/d-u1| = u[1]).
    assign("FbdUPriorTri", function(u) {
      d <- exp(u[1])
      stats::dlnorm(d, meanlog = -3.5, sdlog = 1.5, log = TRUE) +
        stats::plogis(u[2], log.p = TRUE) + stats::plogis(-u[2], log.p = TRUE) +
        stats::plogis(u[3], log.p = TRUE) + stats::plogis(-u[3], log.p = TRUE)
    }, envir = globalenv())
  }
  # Force joint prior ON for this check
  Sys.setenv(CET_FBD_BLOCK = "1", CET_JOINT_FBD = "1")
  .cet$useJointFbd <- TRUE
  .cet$blockRounds <- 1L
  m <- MakeModel(beta)
  pri <- CetPriors()[fbdNames]
  start <- c(list(lambda = 0.2, mu = 0.15, psi = 0.01), fixed)
  # No characters: pass NULL and set power 0
  .cet$power <- 1
  run <- TempoMCMC(tt, m, start, pri, nIter = nIterCet, burnin = 500L, thin = 5L,
                   nSlice = 20L)
  smp <- run$samples
  smp <- smp[seq_len(nrow(smp)) > burnFrac * nrow(smp), ]
  res <- Derived(smp$lambda, smp$mu, smp$psi)
  attr(res, "acceptance") <- run$acceptance
  res
}

jobs <- c(lapply(seq_len(nChain), function(k) list(kind = "oracle",      beta = 0, seed = 100 + k)),
          lapply(seq_len(nChain), function(k) list(kind = "cet",         beta = 0, seed = 200 + k)),
          lapply(seq_len(nChain), function(k) list(kind = "control",     beta = 0, seed = 300 + k)),
          lapply(seq_len(nChain), function(k) list(kind = "breakUprior", beta = 0, seed = 400 + k)))
cat(sprintf("Running %d chains (cores=%d)...\n", length(jobs), cores))
t0 <- proc.time()[["elapsed"]]
draws <- parallel::mclapply(jobs, function(j) {
  tryCatch(if (j$kind == "oracle") Oracle(j$beta, j$seed)
           else Cet(j$beta, j$seed,
                    control     = (j$kind == "control"),
                    breakUprior = (j$kind == "breakUprior")),
           error = function(e) structure(list(), error = conditionMessage(e)))
}, mc.cores = cores, mc.preschedule = FALSE)
cat(sprintf("%d chains in %.1f min\n", length(jobs), (proc.time()[["elapsed"]] - t0) / 60))
errs <- vapply(draws, function(d) if (is.null(attr(d, "error"))) "" else attr(d, "error"), "")
if (any(nzchar(errs))) {
  cat("errors:\n"); for (e in unique(errs[nzchar(errs)])) cat("  ", e, "\n")
  stop("chains failed")
}

Ess <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 10) return(NA_real_)
  mL <- min(200L, length(x) - 2L)
  a <- suppressWarnings(acf(x, lag.max = mL, plot = FALSE)$acf[-1])
  a[is.na(a)] <- 0
  s <- 0; k <- 1L
  while (k < mL - 1L) {
    p <- a[k] + a[k + 1L]; if (p <= 0) break
    s <- s + p; k <- k + 2L
  }
  length(x) / (1 + 2 * s)
}
Stat <- function(chains, col, what) {
  vals <- lapply(chains, `[[`, col); x <- unlist(vals)
  if (what == "mean") {
    est <- mean(x); ess <- sum(vapply(vals, Ess, 0))
    se <- stats::sd(x) / sqrt(ess)
  } else {
    q <- as.numeric(what); est <- stats::quantile(x, q, names = FALSE)
    ind <- lapply(vals, function(v) as.numeric(v <= est))
    ess <- sum(vapply(ind, Ess, 0))
    dens <- stats::density(x, n = 512)
    f <- stats::approx(dens$x, dens$y, est)$y
    se <- sqrt(q * (1 - q) / ess) / f
  }
  c(est = est, se = se, ess = ess)
}
cols <- c("logD", "logitTurnover", "logitSampling", "logLambda")
stats <- rbind(data.frame(col = cols, what = "mean"),
               data.frame(col = rep(cols, each = 3), what = rep(c("0.1", "0.5", "0.9"), 4)))
kinds <- vapply(jobs, `[[`, "", "kind")
rows <- list()
for (k in c("cet", "control", "breakUprior")) {
  o <- draws[kinds == "oracle"]; x <- draws[kinds == k]
  for (i in seq_len(nrow(stats))) {
    so <- Stat(o, stats$col[i], stats$what[i])
    sx <- Stat(x, stats$col[i], stats$what[i])
    rows[[length(rows) + 1L]] <- data.frame(
      sampler = k, statistic = paste(stats$what[i], stats$col[i]),
      oracle = so[["est"]], oracleSE = so[["se"]], cet = sx[["est"]], cetSE = sx[["se"]],
      z = (sx[["est"]] - so[["est"]]) / sqrt(sx[["se"]]^2 + so[["se"]]^2),
      essOracle = so[["ess"]], essCet = sx[["ess"]])
  }
}
res <- do.call(rbind, rows)
print(res, digits = 4, row.names = FALSE)
utils::write.csv(res, file.path(outDir, "prior-check.csv"), row.names = FALSE)
acc <- unlist(lapply(draws[kinds == "oracle"], function(d) attr(d, "acceptance")))
if (length(acc)) cat(sprintf("oracle acceptance %.3f-%.3f\n", min(acc), max(acc)))
fail <- character()
zc <- res$z[res$sampler == "cet"]
zx <- res$z[res$sampler == "control"]
zu <- res$z[res$sampler == "breakUprior"]
cat(sprintf("max |z| CET %.2f, control %.2f, breakUprior %.2f\n",
            max(abs(zc)), max(abs(zx)), max(abs(zu))))
if (any(abs(zc) >= 3.5)) fail <- c(fail, "CET differs from oracle")
if (!any(abs(zx) >= 3.5)) fail <- c(fail, "control not rejected")
if (!any(abs(zu) >= 3.5)) fail <- c(fail, "breakUprior not rejected")
if (length(fail)) {
  cat("PRIOR CHECK FAILED:", paste(fail, collapse="; "), "\n")
} else {
  cat("PRIOR CHECK: all passed (CET z within 3.5, control rejected)\n")
}
