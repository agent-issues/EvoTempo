# Penguin CET pipeline: fixed-tree check of the character likelihood
# (CetMk() on MkCharacters(), common.R).
#
#   Rscript data-raw/empirical/penguins/cet/check-mkv.R [out.csv]
#
# Run from the package root with EvoTempo installed (or CET_LOAD_ALL=1 for
# pkgload::load_all()).  On the round-1 start tree (data/start-tree-round1.nwk,
# on which the oracle was computed) with a strict clock, branch length =
# rate x duration, at rates 0.005, 0.017 and 0.05, in both engines:
# 1. Without Gamma rates and with the ambiguous cells as unknown (the model
#    before #47), the lnL must equal RevBayes's dnPhyloCTMC(type = "Standard",
#    coding = "variable") summed over the six K-partitions.  Oracle: an
#    independent verifier's RevBayes runs (v1.4.1 and a2a8e2db, identical), per
#    partition to 7 significant digits (issue #65).  Tolerance 1e-3.  This checks
#    the loader: columns, numbers of states, tip order, Mkv correction.
# 2. Under the pipeline's model (ambiguity sets, Gamma rates) the two engines
#    must agree, at alpha 0.3, 1 and 3.  There is no RevBayes value for this model
#    on this matrix; RevBayes equivalence of the package's Gamma rates, sets and
#    Mkv correction is in data-raw/gamma-acrv-results/.
# 3. A very large alpha must give the lnL without Gamma rates.
# 4. Power t gives t x lnL, correction and Gamma mixture included.
# 5. Character 81, left out by prepare.R, must be refused by MkCharacters(coding =
#    "variable"): all its scored cells may hold one state.
# 6. CET_MKV=none (coding = "all", no Mkv correction), sets included: both
#    engines must equal a pruning in plain R (PlainLnL()), with equal rates and
#    with Gamma rates at the three alphas.
# Writes [out.csv] (default <cetDir>/smoke-results/char-model-check.csv) and
# stops with an error if a check fails.
if (nzchar(Sys.getenv("CET_LOAD_ALL"))) {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
} else {
  suppressMessages(library("EvoTempo"))
}
source("data-raw/empirical/penguins/cet/common.R")
args <- commandArgs(trailingOnly = TRUE)
outFile <- if (length(args)) args[[1]] else file.path(cetDir, "smoke-results", "char-model-check.csv")

dat <- LoadPenguins(file.path(cetDir, "data", "start-tree-round1.nwk"), mkv = "pattern", nRateCat = 4L)
tt <- dat$tree
isSet <- grepl("{", dat$cells, fixed = TRUE)
unknownSets <- replace(dat$cells, isSet, "")
before47 <- CetCharacters(unknownSets, dat$partitions, "pattern", 1L)
equalRates <- CetCharacters(dat$cells, dat$partitions, "pattern", 1L)
dur <- numeric(tt$nTip + tt$nNode)
child <- which(!is.na(tt$parent))
dur[child] <- tt$age[tt$parent[child]] - tt$age[child]
cat(sprintf("%d characters, %d cells with a set of states\n", ncol(dat$cells), sum(isSet)))

oracle <- c("0.005" = -1778.51784, "0.017" = -1656.30055, "0.05" = -1820.97102)
alphas <- c(0.3, 1, 3)
rows <- list()
for (rate in names(oracle)) for (eng in c("cpp", "R")) {
  len <- as.numeric(rate) * dur
  gammaLnL <- vapply(alphas, function(a) CetMk(tt, dat$characters, len, engine = eng, alpha = a, power = 1), 0)
  equal <- CetMk(tt, equalRates, len, engine = eng, power = 1)
  old <- CetMk(tt, before47, len, engine = eng, power = 1)
  rows[[length(rows) + 1L]] <- data.frame(
    rate = as.numeric(rate), engine = eng, before47 = old, revbayesVariable = oracle[[rate]],
    diffRevBayes = old - oracle[[rate]], setsEqualRates = equal,
    gammaAlpha0.3 = gammaLnL[[1]], gammaAlpha1 = gammaLnL[[2]], gammaAlpha3 = gammaLnL[[3]],
    diffLargeAlpha = CetMk(tt, dat$characters, len, engine = eng, alpha = 1e6, power = 1) - equal,
    powerHalfDiff = CetMk(tt, dat$characters, len, engine = eng, alpha = 1, power = 0.5) - gammaLnL[[2]] / 2)
}
res <- do.call(rbind, rows)
print(res, digits = 10, row.names = FALSE)
fail <- character()

# CET_MKV=none against a pruning written here, from the cells and the Mk
# transition probabilities only (#185)
GammaRates <- function(alpha, n) {
  # Mean of each of n equal-probability classes of Gamma(alpha, alpha)
  cut <- stats::qgamma(seq(0, 1, length.out = n + 1L), alpha, alpha)
  n * diff(stats::pgamma(cut, alpha + 1, alpha))
}
PlainLnL <- function(tree, cells, nState, len, rates = 1) {
  n <- tree$nTip + tree$nNode
  # Children before parents; a sampled ancestor (zero-length tip) before its node
  up <- order(tree$age, seq_len(n) > tree$nTip)
  sum(vapply(seq_len(ncol(cells)), function(j) {
    K <- nState[[j]]
    site <- vapply(rates, function(r) {
      partial <- matrix(1, K, n)
      for (i in seq_len(tree$nTip)) {
        cell <- gsub("[{}]", "", cells[tree$tipLabel[[i]], j])
        if (nzchar(cell)) partial[!(seq_len(K) - 1L) %in% as.integer(strsplit(cell, "")[[1]]), i] <- 0
      }
      for (i in setdiff(up, tree$root)) {
        stay <- exp(-K / (K - 1) * r * len[[i]])
        at <- tree$parent[[i]]
        partial[, at] <- partial[, at] * (stay * partial[, i] + (1 - stay) * mean(partial[, i]))
      }
      mean(partial[, tree$root])
    }, 0)
    log(mean(site))
  }, 0))
}
noneEqual <- CetCharacters(dat$cells, dat$partitions, "none", 1L)
noneGamma <- CetCharacters(dat$cells, dat$partitions, "none", 4L)
none <- do.call(rbind, lapply(names(oracle), function(rate) {
  len <- as.numeric(rate) * dur
  do.call(rbind, lapply(c(NA, alphas), function(a) {
    Engine <- function(eng) {
      if (is.na(a)) return(CetMk(tt, noneEqual, len, engine = eng, power = 1))
      CetMk(tt, noneGamma, len, engine = eng, alpha = a, power = 1)
    }
    data.frame(rate = as.numeric(rate), alpha = a, cpp = Engine("cpp"), R = Engine("R"),
               plain = PlainLnL(tt, dat$cells, dat$partitions$nState, len, if (is.na(a)) 1 else GammaRates(a, 4L)))
  }))
}))
cat("CET_MKV=none (alpha NA: equal rates)\n")
print(none, digits = 10, row.names = FALSE)
noneDiff <- max(abs(none$cpp - none$plain), abs(none$R - none$plain))
cat(sprintf("max |engine - plain pruning| = %.3g\n", noneDiff))
if (!isTRUE(noneDiff < 1e-7)) fail <- c(fail, "CET_MKV=none differs from the plain pruning")
if (!all(none$cpp[is.na(none$alpha)] < res$setsEqualRates[res$engine == "cpp"])) {
  fail <- c(fail, "the Mkv correction does not raise the lnL above CET_MKV=none")
}
if (any(abs(res$diffRevBayes) > 1e-3)) fail <- c(fail, "the lnL of the model before #47 differs from RevBayes")
lnL <- c("before47", "setsEqualRates", "gammaAlpha0.3", "gammaAlpha1", "gammaAlpha3")
engDiff <- max(abs(as.matrix(res[res$engine == "cpp", lnL]) - as.matrix(res[res$engine == "R", lnL])))
cat(sprintf("max |cpp - R| = %.3g\n", engDiff))
if (engDiff > 1e-8 * max(abs(res$gammaAlpha1))) fail <- c(fail, "the engines disagree")
if (any(abs(res$diffLargeAlpha) > 0.01)) fail <- c(fail, "alpha = 1e6 differs from equal rates")
if (any(abs(res$powerHalfDiff) > 1e-9)) fail <- c(fail, "power does not scale the lnL")

# Character 81 of ../penguins_morph.nex, read as in prepare.R
nex <- trimws(readLines(file.path(dirname(cetDir), "penguins_morph.nex"), warn = FALSE))
nex <- nex[sub("\\s.*$", "", nex) %in% tt$tipLabel & grepl("^\\S+\\s+\\S{202,}$", nex)]
split <- regmatches(sub("^\\S+\\s+", "", nex), gregexpr("\\{[^}]*\\}|[^ ]", sub("^\\S+\\s+", "", nex)))
stopifnot(length(nex) == tt$nTip, lengths(split) == 202L)
c81 <- matrix(vapply(split, `[[`, "", 81), dimnames = list(sub("\\s.*$", "", nex), "c81"))
cat("Character 81:", paste(names(table(c81)), table(c81), sep = " x ", collapse = ", "), "\n")
refused <- tryCatch({
  MkCharacters(c81, nState = 2, coding = "variable")
  ""
}, error = conditionMessage)
cat("MkCharacters() on character 81:", refused, "\n")
if (!grepl("cannot be variable", refused)) fail <- c(fail, "character 81 is accepted as variable")

dir.create(dirname(outFile), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(res, outFile, row.names = FALSE)
if (length(fail)) stop("check-mkv.R FAILED: ", paste(fail, collapse = "; "))
cat("check-mkv.R: all checks passed\n")
