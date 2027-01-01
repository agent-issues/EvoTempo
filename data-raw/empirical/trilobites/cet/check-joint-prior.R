# Trilobite CET pipeline: bayes-factors.R and summarise.R on chains that sample
# the joint FBD prior (CET_FBD_BLOCK = 1) and on chains that sample its
# marginals (#199).
#
#   Rscript data-raw/empirical/trilobites/cet/check-joint-prior.R [out.txt]
#
# Run from the package root with EvoTempo installed.  Runs tiny real chains in
# tempdir() (a few minutes).  For both priors: eval and summarise.R accept the
# chains under their own setting, with the log prior computed here from its
# parts, and stop under the other, eval leaving no cross.csv.  combine bridges
# joint chains without reweighting, and stops on a mix.
suppressMessages(library("EvoTempo"))
Sys.unsetenv(c("CET_FBD_BLOCK", "CET_JOINT_FBD"))
source("data-raw/empirical/trilobites/cet/common.R")
outFile <- commandArgs(trailingOnly = TRUE)
lines <- fail <- character()
Check <- function(ok, what) {
  lines <<- c(lines, paste(if (isTRUE(ok)) "ok  " else "FAIL", what))
  cat(utils::tail(lines, 1), "\n")
  if (!isTRUE(ok)) fail <<- c(fail, what)
}
rscript <- file.path(R.home("bin"), "Rscript")
Run <- function(script, args, block) {
  out <- System2Env(rscript, c(file.path(cetDir, script), args), env = c(
    CET_FBD_BLOCK = block, CET_NITER = 60, CET_BURNIN = 10, CET_THIN = 5, CET_SEG = 60,
    CET_BF_BURN = 0.25, CET_BF_BETAS = "0,1", CET_BF_MODEL = if (RootSAAllowed()) "full" else "restricted"
  ), unset = "CET_JOINT_FBD")
  list(ok = is.null(attr(out, "status")), out = out)
}
WrongSetting <- function(res) !res$ok && any(grepl("set CET_FBD_BLOCK as the chain had it", res$out))

roots <- c(joint = tempfile("joint"), marginal = tempfile("marginal"))
cells <- c("b0g0", "b1g0")
marginals <- CetPriors()
LogPriorFrom <- list(
  joint = function(par) {
    JointFbdLogPrior(par$lambda, par$mu, par$psi) +
      sum(vapply(c("theta", "s", "rate"), function(p) marginals[[p]](par[[p]]), 0))
  },
  marginal = function(par) {
    sum(vapply(names(marginals), function(p) marginals[[p]](par[[p]]), 0))
  }
)
for (prior in names(roots)) {
  root <- roots[[prior]]
  block <- c(joint = 1, marginal = 0)[[prior]]
  dir.create(root)
  writeLines(c("cell,reps", paste0(cells, ",1")), file.path(root, "launch.csv"))
  Sys.setenv(CET_OUT = root)
  for (cell in cells) {
    run <- Run("run-chain.R", c(cell, 1), block)
    if (!run$ok) stop(paste(run$out, collapse = "\n"))
    dir <- file.path(root, paste0(cell, "_run1"))
    res <- Run("bayes-factors.R", c("eval", dir), block)
    if (!res$ok) writeLines(res$out)
    Check(res$ok, paste(prior, cell, "eval accepts the chain"))
    Check(WrongSetting(Run("bayes-factors.R", c("eval", dir), 1 - block)) &&
            !file.exists(file.path(dir, "cross.csv")),
          paste(prior, cell, "eval under the other prior stops, leaving no cross.csv"))
    Run("bayes-factors.R", c("eval", dir), block)
    cross <- utils::read.csv(file.path(dir, "cross.csv"))
    states <- readRDS(file.path(dir, "seg0001_states.rds"))[cross$sample]
    expected <- vapply(states, function(st) LogPriorFrom[[prior]](st$par), 0)
    Check(max(abs(cross$logPrior - expected)) < 1e-9, paste(prior, cell, "logPrior is that of its parts"))
    Check(all(cross$logJointW == 0) == (prior == "joint"),
          paste(prior, cell, "logJointW is 0 only for the joint prior"))
  }
  res <- Run("bayes-factors.R", c("combine", root), block)
  if (!res$ok) writeLines(res$out)
  edges <- if (res$ok) utils::read.csv(file.path(root, "bayes-factors.csv"))
  Check(identical(nrow(edges), 1L) && is.finite(edges$logBF),
        paste(prior, "combine bridges the two cells"))
  if (prior == "joint") {
    Check(length(edges$logBF) == 1L && isTRUE(all.equal(edges$logBFjointPrior, edges$logBF)),
          "joint combine does not reweight")
  }
  res <- Run("summarise.R", root, block)
  if (!res$ok) writeLines(res$out)
  conv <- if (res$ok) utils::read.csv(file.path(root, "summary", "convergence.csv"))
  Check(res$ok && isTRUE(all.equal(conv$mean, conv$meanJointPrior)) == (prior == "joint"),
        paste(prior, "summarise.R reweights only the marginal prior"))
  Check(WrongSetting(Run("summarise.R", root, 1 - block)),
        paste(prior, "summarise.R under the other prior stops"))
}
unlink(file.path(roots[["joint"]], "b1g0_run1"), recursive = TRUE)
invisible(file.copy(file.path(roots[["marginal"]], "b1g0_run1"), roots[["joint"]], recursive = TRUE))
res <- Run("bayes-factors.R", c("combine", roots[["joint"]]), 1)
Check(!res$ok && any(grepl("marginal: b1g0_run1", res$out)) &&
        !file.exists(file.path(roots[["joint"]], "bayes-factors.csv")),
      "combine stops on a mix of the two priors")
unlink(roots, recursive = TRUE)
if (length(outFile)) writeLines(lines, outFile[[1]])
if (length(fail)) stop("check-joint-prior.R FAILED: ", paste(fail, collapse = "; "))
cat("check-joint-prior.R: all checks passed\n")
