# Profiling driver: TempoMCMC() on the data, priors and moves of an empirical
# pipeline, continued from a checkpoint after burn-in.
#
# Usage: Rscript dev/profiling/drivers/empirical.R <penguins|hymenoptera>
#          <beta> <gamma> [nIter] [burnin] [K]
# Defaults: 200 iterations, 300 of burn-in, K = 26.  Run from the package root.
# EVOTEMPO_LIB: library to profile (default: installed EvoTempo).
# EVOTEMPO_RPROF: file for Rprof() output of the continued chain.
# EVOTEMPO_OUT: file for its samples, to compare two builds with identical().
args <- commandArgs(trailingOnly = TRUE)
data <- args[[1]]
beta <- as.numeric(args[[2]])
gamma <- as.numeric(args[[3]])
Setting <- function(i, default) if (length(args) >= i) as.numeric(args[[i]]) else default
nIter <- Setting(4, 200)
Sys.setenv(CET_NBIN = Setting(6, 26))
lib <- Sys.getenv("EVOTEMPO_LIB", "")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
library("EvoTempo")
source(file.path("data-raw", "empirical", data, "cet", "common.R"))

model <- CetModel(beta, gamma)
if (data == "penguins") {
  dat <- LoadPenguins(file.path(cetDir, "data", "start-tree.nwk"))
  priors <- CetPriors()
  par <- CetStart(1L, dat$tree, model, dat$characters, priors, 20)
} else {
  cell <- which(cells$beta == beta & cells$gamma == gamma)
  src <- StartTreeFor(ChainIndex(cell, 1L))
  dat <- LoadHymenoptera(src$file)
  priors <- CetPriors(beta)
  par <- CetStart(1L, src$sample, dat$tree, model, dat$characters, priors, 20)
}
set.seed(1)
warm <- TempoMCMC(
  dat$tree, model, as.list(stats::setNames(unlist(par), names(par))), priors,
  nIter = 0, burnin = Setting(5, 300), nSlice = 20,
  moves = CetMoves(dat$tree, dat$characters, model),
  characters = dat$characters, agePriors = CetAgePriors(),
  charPriors = CetCharPriors()
)
rprof <- Sys.getenv("EVOTEMPO_RPROF", "")
if (nzchar(rprof)) Rprof(rprof, interval = 0.01)
time <- system.time(run <- TempoMCMC(resume = warm$checkpoint, nIter = nIter, thin = 10))
if (nzchar(rprof)) Rprof(NULL)
cat("Seconds per iteration: user", time[["user.self"]] / nIter, "elapsed",
    time[["elapsed"]] / nIter, "\n")
out <- Sys.getenv("EVOTEMPO_OUT", "")
if (nzchar(out)) saveRDS(run$samples, out)
