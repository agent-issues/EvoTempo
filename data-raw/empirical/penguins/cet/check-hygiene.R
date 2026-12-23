# Penguin CET pipeline: checks of the seed and resume guards of run-chain.R and
# of the grid and variant handling of `bayes-factors.R eval` (#93, #76, #140),
# on tiny real chains (11 bins, 4 slices, 10 iterations per segment; seconds).
# The combine outputs and ladders (#92, #96) are in check-labels.R section 10,
# the diagnostics (#94) in check-summarise.R.
#
#   Rscript data-raw/empirical/penguins/cet/check-hygiene.R
#
# Run from the package root with EvoTempo installed (or CET_LOAD_ALL=1).
# 1. DefaultSeed(): the production cells keep 1000 * cell + rep; every other
#    label gets its own seed (before: every power of a replicate shared one).
# 2. A production chain's checkpoint records nBin, zMax, seed and the cell
#    origin; a resume with another seg, thin, nBin, zMax, seed, or with the cell
#    given by label (CET_CELL=b0g0, the production chain's directory), stops
#    naming the field; the same settings continue (#93, #76).
# 3. A checkpoint from before these records (fields removed) still resumes, says
#    in progress.txt what it could not check, and stops if the number of bins of
#    the run differs from that of its stored states (#140).
# 4. eval takes the grid from the chain's checkpoint: without CET_NBIN it scores a
#    K = 11 chain on 11 bins (the default K = 26 crashed the package, #140), a
#    conflicting CET_NBIN stops, an older checkpoint's bins come from its stored
#    state, and a checkpoint with no Mkv variant is refused (#76, PR43d-3).
Sys.unsetenv(c("CET_MAX_SEG", "CET_MAX_SEG_RUNG", "CET_NBIN", "CET_ZMAX", "CET_SEED", "CET_CELL",
               "CET_POWER", "CET_MKV"))
if (nzchar(Sys.getenv("CET_LOAD_ALL"))) {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
} else {
  suppressMessages(library(EvoTempo))
}
source("data-raw/empirical/penguins/cet/common.R")
rscript <- file.path(R.home("bin"), "Rscript")
fail <- character()
Check <- function(ok, what) {
  cat(sprintf("%s %s\n", if (isTRUE(ok)) "ok  " else "FAIL", what))
  if (!isTRUE(ok)) fail <<- c(fail, what)
}

# ---- 1. Seeds ------------------------------------------------------------------
prod <- expand.grid(cell = 1:4, rep = 1:4)
prodSeeds <- mapply(function(cell, rep) {
  DefaultSeed(cell, rep, sprintf("%s_run%d", CellLabel(cells$beta[cell], cells$gamma[cell]), rep), TRUE)
}, prod$cell, prod$rep)
Check(identical(prodSeeds, 1000 * prod$cell + prod$rep), "production cells keep seed 1000 * cell + rep")
Seed <- function(label) DefaultSeed(0L, 1L, label, FALSE)
stones <- sprintf("b1g1_t%s_run1", vapply((1:32 / 32)^(1 / 0.3), FormatValue, ""))
sSeeds <- vapply(stones, Seed, 0)
Check(!anyDuplicated(sSeeds) && !any(sSeeds %in% 1001:1016),
      "33-stone ladder of one replicate: every stone its own seed, none a production seed")
rungs <- sprintf("%s_run%d", rep(c("b0.5g0", "b0.5g1", "b0.25g0"), each = 4), 1:4)
Check(!anyDuplicated(vapply(rungs, Seed, 0)), "labelled rungs: distinct seeds across cells and replicates")
Check(Seed("b1g1_mkvallTips_run1") != Seed("b1g1_run1") && Seed("b1g1_run1") != 1004,
      "a production label given by CET_CELL, and its other Mkv variant, do not take the production seed")
Check(Seed("b0.5g1_t0.3_run2") == 336072330 && DefaultSeed(0L, 2L, "b0.5g1_t0.3_run2", FALSE) == 336072330 &&
        Seed("b1g1_t0.5_run1") == 189054924, "derived seeds are the pinned values (they must never change)")
Check(all(sSeeds == floor(sSeeds) & sSeeds < 2^31 - 1), "derived seeds are valid set.seed() integers")

# ---- 2. Resume guards -------------------------------------------------------------
root <- tempfile("hygiene")
dir.create(root)
base <- c(CET_BURNIN = "4", CET_THIN = "5", CET_SEG = "10", CET_NITER = "10", CET_NBIN = "11",
          CET_NSLICE = "4", CET_BF_BURN = "0.25")
Run <- function(script, args, env = character(), out = root, unset = character()) {
  e <- c(base, CET_OUT = out)
  e[names(env)] <- env
  e <- e[!names(e) %in% unset]
  # System2Env() (common.R): system2(env = ) does not reach Rscript on Windows (#158)
  res <- System2Env(rscript, c(file.path(cetDir, script), args), env = e, unset = unset)
  st <- attr(res, "status")
  list(out = as.character(res), status = if (is.null(st)) 0L else st)
}
Says <- function(res, pattern) any(grepl(pattern, res$out))
chain <- file.path(root, "b0g0_run1")
r <- Run("run-chain.R", c("1", "1"))
Check(r$status == 0L && file.exists(file.path(chain, "checkpoint.rds")), "a one-segment production chain runs")
ckp <- readRDS(file.path(chain, "checkpoint.rds"))
Check(identical(ckp$nBin, 11L) && identical(ckp$zMax, 5) && ckp$seed == 1001 && identical(ckp$cell, 1L) &&
        ckp$thin == 5 && ckp$seg == 10,
      "the checkpoint records nBin, zMax, seed, cell origin, thin and seg")
Next <- c(CET_NITER = "20")
Refused <- function(what, env, pattern, cell = "1") {
  r <- Run("run-chain.R", c(cell, "1"), c(Next, env))
  Check(r$status != 0L && Says(r, pattern), sprintf("resume refused: %s", what))
}
Refused("seg 10 -> 20", c(CET_SEG = "20"), "differs in: seg: checkpoint 10, this run 20")
Refused("thin 5 -> 10", c(CET_THIN = "10"), "thin: checkpoint 5, this run 10")
Refused("CET_NBIN 11 -> 13", c(CET_NBIN = "13"), "nBin: checkpoint 11, this run 13")
Refused("CET_ZMAX 5 -> 4", c(CET_ZMAX = "4"), "zMax: checkpoint 5, this run 4")
Refused("CET_SEED 1001 -> 5", c(CET_SEED = "5"), "seed 1001; this run has seed 5")
# (the production chain's own start tree, so that the start-tree guard, which
# stops such a job first, does not mask the cell guard)
tree1 <- file.path(cetDir, "data", "start-trees", "start-tree-01.nwk")
Refused("production chain named by label (CET_CELL=b0g0), same seed",
        c(CET_SEED = "1001", CET_START_TREE = tree1),
        "is a production chain: run it by cell index", cell = "b0g0")
Refused("production chain named by label (CET_CELL=b0g0), default seed", c(CET_START_TREE = tree1),
        "is a production chain: run it by cell index", cell = "b0g0")
Check(length(Sys.glob(file.path(chain, "seg*_samples.csv"))) == 1L, "the refused resumes wrote nothing")
# A fresh start beside segments of an earlier chain (#185): refused, nothing written
ckpFile <- file.path(chain, "checkpoint.rds")
invisible(file.rename(ckpFile, paste0(ckpFile, ".bak")))
seg1 <- file.path(chain, "seg0001_samples.csv")
seg2 <- file.path(chain, "seg0002_samples.csv")
segMd5 <- tools::md5sum(seg1)
invisible(file.copy(seg1, seg2))
Refused("segments without a checkpoint", character(),
        "2 segment\\(s\\) \\(seg0001_samples.csv, seg0002_samples.csv\\) but no checkpoint")
Check(!file.exists(ckpFile) && identical(tools::md5sum(seg1), segMd5), "the refused fresh start wrote nothing")
invisible(file.remove(seg2, paste0(ckpFile, ".bak")))
# Segment 1 alone: the chain was killed before its first checkpoint
r <- Run("run-chain.R", c("1", "1"))
Check(r$status == 0L && file.exists(ckpFile) && identical(tools::md5sum(seg1), segMd5),
      "a chain killed before its first checkpoint starts again, and writes the same segment")
accFile <- file.path(chain, "acceptance.csv")
Once <- function(f, by) {
  x <- utils::read.csv(f)
  nrow(x) > 0L && !anyDuplicated(x[, c("segment", by)])
}
Check(Once(accFile, "move"), "and acceptance.csv has its moves once")
# As a chain killed between segment 2's rows and its checkpoint leaves it (#187)
acc <- utils::read.csv(accFile)
utils::write.csv(rbind(acc, transform(acc, segment = 2, rate = -1)), accFile, row.names = FALSE)
r <- Run("run-chain.R", c("1", "1"), Next)
Check(r$status == 0L && file.exists(file.path(chain, "seg0002_samples.csv")),
      "the same settings continue the chain to segment 2")
acc2 <- utils::read.csv(accFile)
Check(Once(accFile, "move") && identical(unique(acc2$segment), 1:2) && !any(acc2$rate %in% -1) &&
        isTRUE(all.equal(acc2[acc2$segment == 1, ], acc)),
      "a segment run again replaces its rows of acceptance.csv, and keeps the others")
# Coupled chains: the same for swaps.csv
coupled <- c(CET_OUT = file.path(root, "coupled"), CET_NCHAIN = "2")
swapFile <- file.path(root, "coupled", "b0g0_run1", "swaps.csv")
first <- Run("run-chain.R", c("1", "1"), coupled)
invisible(file.remove(file.path(dirname(swapFile), "checkpoint.rds")))
invisible(file.create(file.path(dirname(swapFile), "acceptance.csv")))
r <- Run("run-chain.R", c("1", "1"), coupled)
Check(first$status == 0L && r$status == 0L && Once(swapFile, "hotter") &&
        Once(file.path(dirname(swapFile), "acceptance.csv"), "move"),
      "a coupled chain started again has its swaps once in swaps.csv, and fills an empty acceptance.csv")
if (r$status != 0L) cat(utils::tail(r$out, 5), sep = "\n")

# ---- Line ends of prepare.R's files --------------------------------------------------
# Chains record md5s of them, so they are the same on every platform (#185)
copy <- tempfile("prepare")
from <- list.files("data-raw/empirical/penguins", full.names = TRUE)
from <- from[!dir.exists(from)]
dir.create(file.path(copy, cetDir), recursive = TRUE)
invisible(file.copy(from, file.path(copy, "data-raw/empirical/penguins")))
invisible(file.copy(file.path(cetDir, c("prepare.R", "data")), file.path(copy, cetDir), recursive = TRUE))
prepared <- c("data/characters.csv", "data/partitions.csv")
invisible(file.remove(file.path(copy, cetDir, prepared)))
old <- setwd(copy)
res <- system2(rscript, file.path(cetDir, "prepare.R"), stdout = TRUE, stderr = TRUE)
setwd(old)
Bytes <- function(f) readBin(f, "raw", file.size(f))
prepared <- c(prepared, "revbayes/data/taxa.tsv", "revbayes/data/morph_2.nex")
Check(all(vapply(file.path(copy, cetDir, prepared), function(f) {
  file.exists(f) && file.size(f) > 0 && !any(Bytes(f) == as.raw(13L))
}, NA)), "prepare.R writes no carriage returns")
unlink(copy, recursive = TRUE)

# ---- 3. A checkpoint from before the records -------------------------------------------
legacyRoot <- file.path(root, "legacy")
dir.create(legacyRoot)
legacy <- file.path(legacyRoot, "b0g0_run1")
Run("run-chain.R", c("1", "1"), out = legacyRoot)
# As an older build wrote it: no record of the grid, the seed or the cell origin
ck <- readRDS(file.path(legacy, "checkpoint.rds"))
ck[c("nBin", "zMax", "seed", "cell")] <- NULL
saveRDS(ck, file.path(legacy, "checkpoint.rds"))
r <- Run("run-chain.R", c("1", "1"), c(Next, CET_NBIN = "13"), out = legacyRoot)
Check(r$status != 0L && Says(r, "nBin: checkpoint 11, this run 13"),
      "legacy checkpoint: a run with another number of bins than its states stops (#140)")
r <- Run("run-chain.R", c("1", "1"), Next, out = legacyRoot)
progress <- readLines(file.path(legacy, "progress.txt"))
Check(r$status == 0L && any(grepl("not recorded in this checkpoint, so not checked: zMax, seed, cell origin",
                                  progress)),
      "legacy checkpoint: resumes, and logs what it could not check")
Check(file.exists(file.path(legacy, "seg0002_samples.csv")), "legacy checkpoint: the resumed segment is written")
ck <- readRDS(file.path(legacy, "checkpoint.rds"))
Check(is.null(ck$seed) && is.null(ck$cell),
      "legacy checkpoint: the resume does not stamp this job's seed or cell origin on it")
# A label job on a checkpoint that records no cell origin must not extend the production chain
r <- Run("run-chain.R", c("b0g0", "1"), c(Next, CET_START_TREE = file.path(cetDir, "data", "start-trees", "start-tree-01.nwk")),
         out = legacyRoot)
Check(r$status != 0L && Says(r, "is a production chain: run it by cell index") &&
        length(Sys.glob(file.path(legacy, "seg*_samples.csv"))) == 2L,
      "CET_CELL=b0g0 at power 1 is refused, on a legacy checkpoint too")
r <- Run("run-chain.R", c("b0g0", "1"), c(CET_MKV = "allTips"), out = legacyRoot)
Check(r$status != 0L && Says(r, "is a production chain: run it by cell index"),
      "CET_CELL=b0g0 at power 1 is refused for the allTips variant too")
r <- Run("run-chain.R", c("4", "3"))
Check(r$status == 0L && readRDS(file.path(root, "b1g1_run3", "checkpoint.rds"))$seed == 4003,
      "production cell 4, replicate 3 runs with seed 4003")

# ---- 4. eval ------------------------------------------------------------------------
r <- Run("bayes-factors.R", c("eval", chain), unset = "CET_NBIN")
Check(r$status == 0L && file.exists(file.path(chain, "cross.csv")),
      "eval without CET_NBIN scores a K = 11 chain on its own grid (before: K = 26)")
unlink(file.path(chain, "cross.csv"))
r <- Run("bayes-factors.R", c("eval", chain), c(CET_NBIN = "26"))
Check(r$status != 0L && Says(r, "CET_NBIN is 26, but .*has 11 bins") && !file.exists(file.path(chain, "cross.csv")),
      "eval with a CET_NBIN that disagrees with the checkpoint stops")
r <- Run("bayes-factors.R", c("eval", chain), c(CET_ZMAX = "4"), unset = "CET_NBIN")
Check(r$status != 0L && Says(r, "CET_ZMAX is 4, but .*has z \\+-5"), "eval with a conflicting CET_ZMAX stops")
# (the resume above wrote a checkpoint with the records: take them out again)
ck <- readRDS(file.path(legacy, "checkpoint.rds"))
ck[c("nBin", "zMax", "seed", "cell")] <- NULL
saveRDS(ck, file.path(legacy, "checkpoint.rds"))
r <- Run("bayes-factors.R", c("eval", legacy), out = legacyRoot, unset = "CET_NBIN")
Check(r$status == 0L && Says(r, "checkpoint predates the grid record: 11 bins read from its stored state") &&
        file.exists(file.path(legacy, "cross.csv")),
      "eval of a checkpoint without nBin reads the bins from its stored state")
noMkv <- readRDS(file.path(legacy, "checkpoint.rds"))
noMkv$mkv <- NULL
saveRDS(noMkv, file.path(legacy, "checkpoint.rds"))
r <- Run("bayes-factors.R", c("eval", legacy), out = legacyRoot, unset = "CET_NBIN")
Check(r$status != 0L && Says(r, "records no Mkv variant") && !file.exists(file.path(legacy, "cross.csv")),
      "eval refuses a checkpoint with no recorded Mkv variant (before: scored as 'pattern')")

# ---- 5. combine refuses chains on different tempo grids (review F1) ---------------------
# Four production cells, one replicate, on one grid (K = 11) or on two (cells 1-2
# at K = 11, cells 3-4 at K = 15)
long <- c(CET_NITER = "40", CET_SEG = "20")
cellLabels <- c("b0g0", "b0g1", "b1g0", "b1g1")
RunCells <- function(rootDir, cellIdx, nBin) {
  for (k in cellIdx) Run("run-chain.R", c(k, "1"), c(long, CET_NBIN = nBin), out = rootDir)
  # eval scores every beta and gamma among the chains under the root: after all ran
  for (k in cellIdx) {
    Run("bayes-factors.R", c("eval", file.path(rootDir, paste0(cellLabels[k], "_run1"))),
        long, out = rootDir, unset = "CET_NBIN")
  }
  utils::write.csv(data.frame(cell = cellLabels, reps = 1), file.path(rootDir, "launch.csv"),
                   row.names = FALSE, quote = FALSE)
}
Combine <- function(rootDir) Run("bayes-factors.R", c("combine", rootDir), long, out = rootDir,
                                 unset = "CET_NBIN")
StripGrid <- function(rootDir) for (l in cellLabels) {
  f <- file.path(rootDir, paste0(l, "_run1"), "cross.csv")
  x <- utils::read.csv(f, check.names = FALSE)
  utils::write.csv(x[, !names(x) %in% c("evalNBin", "evalZMax")], f, row.names = FALSE)
}
one <- file.path(root, "oneGrid")
dir.create(one)
RunCells(one, 1:4, "11")
x <- utils::read.csv(file.path(one, "b0g0_run1", "cross.csv"))
Check(identical(as.integer(x$evalNBin[1]), 11L) && x$evalZMax[1] == 5, "eval records its grid in cross.csv")
r <- Combine(one)
Check(r$status == 0L && file.exists(file.path(one, "bayes-factors.csv")), "one grid: combine writes the bridges")
mixed <- file.path(root, "twoGrids")
dir.create(mixed)
file.copy(file.path(one, c("b0g0_run1", "b0g1_run1")), mixed, recursive = TRUE)
RunCells(mixed, 3:4, "15")
for (l in cellLabels[1:2]) {
  Run("bayes-factors.R", c("eval", file.path(mixed, paste0(l, "_run1"))), long, out = mixed,
      unset = "CET_NBIN")
}
r <- Combine(mixed)
Check(r$status != 0L && Says(r, "do not share one tempo grid: bins .*b1g0_run1.* at 15") &&
        !file.exists(file.path(mixed, "bayes-factors.csv")),
      "two grids: combine stops, naming the chains, and writes no Bayes factor (before: four bridges)")
# cross.csv files written before the grid record: the grid comes from the checkpoints
StripGrid(one)
StripGrid(mixed)
r <- Combine(one)
Check(r$status == 0L && Says(r, "grid taken from the checkpoint") && file.exists(file.path(one, "bayes-factors.csv")),
      "cross.csv without the grid: one grid still combines, taking it from the checkpoints, and says so")
r <- Combine(mixed)
Check(r$status != 0L && Says(r, "do not share one tempo grid"),
      "cross.csv without the grid: two grids still stop")
unlink(root, recursive = TRUE)
if (length(fail)) stop("check-hygiene.R FAILED: ", paste(fail, collapse = "; "))
cat("check-hygiene.R: all checks passed\n")
