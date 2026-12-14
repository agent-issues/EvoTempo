# Penguin CET pipeline: do two chains that the launch scripts can start ever
# share a random-number seed (#68)?
#
#   Rscript data-raw/empirical/penguins/cet/check-seeds.R
#
# Run from the package root with EvoTempo installed (or CET_LOAD_ALL=1).
# Sections 1-4 are arithmetic on labels; section 5 runs two tiny real chains
# (11 bins, 10 iterations; seconds).
#
# The seed of a fresh chain is CET_SEED, or else DefaultSeed() (common.R):
# 1000 * cell + rep for the production chains (cell index 1-4, power 1, default
# Mkv variant), and for every other chain a hash of its full label (cell, Mkv
# variant, power, replicate).  A resumed chain is not seeded at all: it
# restores the random-number state in its checkpoint (run-chain.R).
#
# 1. Production: the 4 cells x replicates of run-array.sh keep 1000 * cell + rep.
# 2. Default seeds of every other chain that run-array.sh and smoke.sh can
#    start: cell labels (the production cells, which run-chain.R accepts by
#    label only at a power other than 1 or with another variant, and the ladder
#    rungs) x the three Mkv variants x power 1 and the powers of the three
#    ladders in use x replicates.  No two labels share a seed, none has a
#    production seed, and each is a valid set.seed() integer.
# 3. The explicit seeds (CET_SEED) of rung-array.sh, ml-ladder.sh and
#    mc3-pilot.sh, with the bases the README records: distinct from each other
#    and from sections 1 and 2.  Without a base (RUNG_SEED, ML_SEED) those
#    scripts set no CET_SEED, and the chain has its default seed of section 2.
# 4. The hash is exact integer arithmetic on ASCII codes, so it is the same on
#    every platform and R version: pinned values, and an independent
#    implementation in integer-valued doubles kept below 2^53.
# 5. run-chain.R uses these seeds: a labelled ladder stone and a production
#    cell with another Mkv variant record the seed computed here, in the
#    checkpoint and in progress.txt.
# Stops if any check fails.
Sys.unsetenv(c("CET_SEED", "CET_CELL", "CET_POWER", "CET_MKV", "CET_NBIN", "CET_ZMAX"))
if (nzchar(Sys.getenv("CET_LOAD_ALL"))) {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
} else {
  suppressMessages(library("EvoTempo"))
}
source("data-raw/empirical/penguins/cet/common.R")
fail <- character()
Check <- function(ok, what) {
  cat(sprintf("%s %s\n", if (isTRUE(ok)) "ok  " else "FAIL", what))
  if (!isTRUE(ok)) fail <<- c(fail, what)
}
# The seed of a fresh chain without CET_SEED, as run-chain.R derives it from
# its arguments: `cellArg` an index 1-4 or a label b<beta>g<gamma>
ChainSeed <- function(cellArg, rep, power = 1, mkv = "pattern") {
  byIndex <- grepl("^[0-9]+$", cellArg)
  cell <- if (byIndex) as.integer(cellArg) else 0L
  beta <- if (byIndex) cells$beta[cell] else as.numeric(sub("^b([0-9.]+)g.*$", "\\1", cellArg))
  gamma <- if (byIndex) cells$gamma[cell] else as.numeric(sub("^b[0-9.]+g([0-9.]+)$", "\\1", cellArg))
  label <- paste0(CellLabel(beta, gamma), MkvSuffix(mkv))
  if (power != 1) label <- sprintf("%s_t%s", label, FormatValue(power))
  chainLabel <- sprintf("%s_run%d", label, rep)
  list(label = chainLabel,
       seed = DefaultSeed(cell, rep, chainLabel, production = cell > 0L && power == 1 && mkv == "pattern"))
}
# ChainSeed() of every row of `g` (cell, rep, power, mkv)
Seeds <- function(g) {
  x <- Map(ChainSeed, as.character(g$cell), g$rep, g$power, g$mkv)
  data.frame(label = vapply(x, `[[`, "", "label"), seed = vapply(x, `[[`, 0, "seed"), row.names = NULL)
}

# ---- 1. Production ---------------------------------------------------------------
reps <- 1:8
prod <- expand.grid(rep = reps, cell = 1:4, power = 1, mkv = "pattern", stringsAsFactors = FALSE)
prod <- cbind(Seeds(prod), prod[c("cell", "rep")])
Check(identical(prod$seed, 1000 * prod$cell + prod$rep) && !anyDuplicated(prod$seed),
      sprintf("production: %d chains (4 cells x %d replicates) keep seed 1000 * cell + rep, all distinct",
              nrow(prod), length(reps)))
Check(identical(prod$seed[prod$rep <= 4], as.numeric(c(1001:1004, 2001:2004, 3001:3004, 4001:4004))),
      "production: the 16 chains of the stage-1 launch have seeds 1001-1004, ..., 4001-4004")

# ---- 2. Default seeds of every other chain ---------------------------------------------
corner <- c("b0g0", "b0g1", "b1g0", "b1g1")
rungs <- c(paste0("b0g", c(0.125, 0.25, 0.375, 0.5, 0.75)), paste0("b1g", c(0.125, 0.25, 0.375, 0.5, 0.75)),
           "b0.25g0", "b0.5g0", "b0.75g0", "b0.25g1", "b0.5g1", "b0.75g1")
# Powers: 1; the 64 of ml-ladder.sh, (j / 64)^5; the 33- and 17-point ladders
# (k / n)^(1 / 0.3) of the stepping-stone runs (check-labels.R section 1)
powers <- sort(unique(c(1, (0:63 / 64)^5, (0:32 / 32)^(1 / 0.3), (0:16 / 16)^(1 / 0.3))))
variants <- c("pattern", "allTips", "none")
grid <- expand.grid(cell = c(corner, rungs), mkv = variants, power = powers, rep = reps,
                    stringsAsFactors = FALSE)
# run-chain.R refuses a production cell named by label at power 1, whatever
# the variant: those chains are run by index (below)
grid <- grid[!(grid$cell %in% corner & grid$power == 1), ]
other <- Seeds(grid)
# By index: the smoke run and run-array.sh at another power or variant
byIndex <- expand.grid(cell = 1:4, mkv = variants, power = powers, rep = reps, stringsAsFactors = FALSE)
byIndex <- byIndex[!(byIndex$mkv == "pattern" & byIndex$power == 1), ]
idx <- Seeds(byIndex)
# A cell named by index or by its label is one chain (one label, one directory)
both <- merge(idx, other, by = "label")
Check(nrow(both) == sum(byIndex$power != 1) && all(both$seed.x == both$seed.y),
      "a chain named by cell index or by cell label has one label and one seed")
other <- unique(rbind(other, idx))
cat(sprintf("     %d labelled chains: %d cell labels x %d variants x %d powers x %d replicates, less the refused\n",
            nrow(other), length(c(corner, rungs)), length(variants), length(powers), length(reps)))
Check(!anyDuplicated(other$label) && !anyDuplicated(other$seed),
      sprintf("default seeds: %d distinct labels have %d distinct seeds", nrow(other),
              length(unique(other$seed))))
if (anyDuplicated(other$seed)) {
  dup <- other[other$seed %in% other$seed[duplicated(other$seed)], ]
  print(dup[order(dup$seed), ], row.names = FALSE)
}
Check(!any(other$seed %in% prod$seed) && all(other$seed >= 1e6),
      "default seeds: none is a production seed (all are at least 1e6)")
Check(all(other$seed == floor(other$seed) & other$seed <= .Machine$integer.max) &&
        all(prod$seed <= .Machine$integer.max),
      "every seed is a whole number within R's integer range")

# ---- 3. Explicit seeds of the other launch scripts ---------------------------------------
# rung-array.sh: CET_SEED = RUNG_SEED + rep (bases: README, "Production runs")
rungBase <- c(b0g0.25 = 510000, b0g0.5 = 520000, b0g0.75 = 530000, b0g0.125 = 540000, b0g0.375 = 550000,
              b1g0.25 = 610000, b1g0.5 = 620000, b1g0.75 = 630000, b1g0.125 = 640000, b1g0.375 = 650000)
rung <- as.vector(outer(rungBase, reps, `+`))
# ml-ladder.sh: CET_SEED = ML_SEED + 100 j + rep, j = 0 .. 63 (bases: README,
# "Common-footing marginal likelihoods")
ml <- unlist(lapply(c(b0g0 = 700000, b1g0 = 800000), function(base) {
  as.vector(outer(100 * 0:63, reps, `+`)) + base
}))
# mc3-pilot.sh: CET_SEED = 120000 + 1000 arm + rep, arm = 1, 2, 3
mc3 <- as.vector(outer(120000 + 1000 * 1:3, 1:4, `+`))
explicit <- c(rung, ml, mc3)
Check(!anyDuplicated(explicit),
      sprintf("explicit seeds: %d rung, %d power-ladder and %d pilot seeds are distinct", length(rung),
              length(ml), length(mc3)))
Check(!any(explicit %in% c(prod$seed, other$seed)) && all(explicit < 1e6) && all(explicit > max(prod$seed)),
      "explicit seeds: none is a production seed or a default seed (all lie between them)")
# The formulas hold for up to 99 replicates (ml-ladder.sh: 100 j + rep) and 999
# (production: 1000 * cell + rep); the launches use 4 to 8
Check(max(reps) < 100, "the replicates checked are within the range where the formulas cannot collide")

# ---- 4. The hash is platform-independent ---------------------------------------------------
Check(all(utf8ToInt(paste(c(other$label, prod$label), collapse = "")) < 128L),
      "chain labels are ASCII, so utf8ToInt() gives the same codes everywhere")
# An independent implementation: Horner's rule with the remainder taken by
# floor division; every intermediate value is a whole number below
# 31 * 2000000011 + 127 < 2^53, exact in a double
Hash <- function(label) {
  h <- 0
  for (code in utf8ToInt(label)) {
    x <- h * 31 + code
    stopifnot(x < 2^53)
    h <- x - 2000000011 * floor(x / 2000000011)
  }
  1e6 + h
}
some <- other$label[seq(1, nrow(other), length.out = 2000)]
Check(identical(vapply(some, Hash, 0, USE.NAMES = FALSE),
                vapply(some, function(l) DefaultSeed(0L, 1L, l, FALSE), 0, USE.NAMES = FALSE)),
      "DefaultSeed() equals an independent exact implementation on 2000 labels")
Check(ChainSeed("b0.5g1", 2, 0.3)$seed == 336072330 && ChainSeed("b1g1", 1, 0.5)$seed == 189054924 &&
        ChainSeed("4", 1, 1, "allTips")$seed == 1317433493,
      "pinned seeds (they must never change: a resume compares the checkpoint's seed with this one)")

# ---- 5. run-chain.R uses these seeds ----------------------------------------------------------
root <- tempfile("seeds")
dir.create(root)
rscript <- file.path(R.home("bin"), "Rscript")
Run <- function(args, env = character()) {
  e <- c(CET_BURNIN = "4", CET_THIN = "5", CET_SEG = "10", CET_NITER = "10", CET_NBIN = "11",
         CET_NSLICE = "4", CET_OUT = root, env)
  # Set in this process for the call, not through system2(env = ), which on
  # Windows does not reach Rscript
  do.call(Sys.setenv, as.list(e))
  on.exit(Sys.unsetenv(names(e)))
  res <- suppressWarnings(system2(rscript, c(file.path(cetDir, "run-chain.R"), args),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(res, "status")
  if (is.null(st)) 0L else st
}
Recorded <- function(dir, seed) {
  f <- file.path(root, dir, "checkpoint.rds")
  file.exists(f) && identical(as.numeric(readRDS(f)$seed), as.numeric(seed)) &&
    any(grepl(sprintf("seed %s,", format(seed, digits = 12)), readLines(file.path(root, dir, "progress.txt")),
              fixed = TRUE))
}
want <- ChainSeed("b0.5g1", 2, 0.3)
Check(Run(c("b0.5g1", "2"), c(CET_POWER = "0.3")) == 0L && Recorded(want$label, want$seed),
      sprintf("run-chain.R b0.5g1 2 at power 0.3 records seed %.0f in the checkpoint and progress.txt", want$seed))
want <- ChainSeed("4", 1, 1, "allTips")
Check(Run(c("4", "1"), c(CET_MKV = "allTips")) == 0L && Recorded(want$label, want$seed),
      sprintf("run-chain.R 4 1 with CET_MKV=allTips records seed %.0f", want$seed))
Check(Run(c("2", "3")) == 0L && Recorded("b0g1_run3", 2003), "run-chain.R 2 3 (production) records seed 2003")
# A resume says which seed the chain started from, and does not reseed
Check(Run(c("2", "3"), c(CET_NITER = "20")) == 0L &&
        any(grepl("resuming after segment 1 (seed 2003)", readLines(file.path(root, "b0g1_run3", "progress.txt")),
                  fixed = TRUE)) &&
        readRDS(file.path(root, "b0g1_run3", "checkpoint.rds"))$seed == 2003,
      "a resumed chain logs the seed of its start and keeps it in the checkpoint")
unlink(root, recursive = TRUE)

if (length(fail)) stop("check-seeds.R FAILED: ", paste(fail, collapse = "; "))
cat("check-seeds.R: all checks passed\n")
