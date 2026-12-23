# Penguin CET pipeline: refusals and outputs of ml-summary.R and stage1-results.R
# on synthetic RevBayes output, without CET chains (#181 F4, #185 D3 and D4).
#
#   Rscript data-raw/empirical/penguins/cet/check-ml-summary.R
#
# Run from the package root with ape, TreeTools, ConsTree and MkPrime
# installed; needs no chain output.  Checks:
# 1. A complete RevBayes ladder (3 stones, two runs) is summarized; without CET
#    chains anchor.txt predicts no difference.
# 2. A ladder without the logs of stones 1 and ML_CATS is refused, also with
#    ML_ALLOW_PARTIAL=1, and the refused run leaves no earlier output.
# 3. ML_ALLOW_PARTIAL=1 leaves out a run without any stone, whose logs are then
#    not needed; without it the run stops the summary.
# 4. An output folder that is also combine's keeps combine's char-model.txt.
# 5. stage1-results.R refuses comparator output from before #47 without having
#    written char-model.txt.
# Stops with an error if a check fails.
source("data-raw/empirical/penguins/cet/ml-helpers.R")
cetDir <- "data-raw/empirical/penguins/cet"
fail <- character()
Check <- function(ok, what) {
  cat(if (isTRUE(ok)) "ok  " else "FAIL", what, "\n")
  if (!isTRUE(ok)) fail <<- c(fail, what)
}
set.seed(185)
root <- tempfile("mlSummary")
rbml <- file.path(root, "rbml")
rb <- file.path(root, "rb")
bfFile <- file.path(root, "bf", "bayes-factors.csv")
outDir <- file.path(root, "out")
for (d in c(file.path(root, "cet"), dirname(bfFile))) dir.create(d, recursive = TRUE)
tree <- readLines(file.path(cetDir, "data", "start-tree.nwk"))
WriteTab <- function(x, f) {
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)
}
n <- 40L
Log <- function() {
  data.frame(Iteration = seq_len(n), Likelihood = stats::rnorm(n, -1700), lambda = stats::runif(n),
             mu = stats::runif(n), psi = stats::runif(n), clock_morph = stats::runif(n),
             alpha_morph = stats::runif(n), origin_time = stats::runif(n, 70, 80),
             root_age = stats::runif(n, 60, 70))
}
Trees <- function() data.frame(Iteration = seq_len(n), fbd_tree = tree)
cats <- 3L
power <- ((cats - seq_len(cats)) / (cats - 1))^(1 / 0.2)
Stones <- function(run) {
  stem <- file.path(rbml, run, "output", paste0("penguins_morph_", run))
  for (k in seq_len(cats)) {
    WriteTab(data.frame(state = seq_len(n), power = power[[k]],
                        likelihood = stats::rnorm(n, -1700 - 50 * (1 - power[[k]]))),
             sprintf("%s_pp_stone_%d.out", stem, k))
  }
  for (k in c(1L, cats)) {
    WriteTab(Log(), sprintf("%s_stone_%d.log", stem, k))
    WriteTab(Trees(), sprintf("%s_stone_%d.trees", stem, k))
  }
}
for (run in c("strict_run1", "ucln_run1")) {
  Stones(run)
  stem <- file.path(rb, run, "output", paste0("penguins_morph_", run))
  WriteTab(Log(), paste0(stem, ".log"))
  WriteTab(Trees(), paste0(stem, ".trees"))
}
Script <- function(script, args, partial = FALSE) {
  # Sys.setenv(): system2(env = ) does not reach Rscript on Windows (#158)
  Sys.setenv(ML_CATS = cats)
  if (partial) Sys.setenv(ML_ALLOW_PARTIAL = "1")
  on.exit(Sys.unsetenv(c("ML_CATS", "ML_ALLOW_PARTIAL")))
  rscript <- file.path(R.home("bin"), "Rscript")
  out <- suppressWarnings(system2(rscript, c(file.path(cetDir, script), args), stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(out = as.character(out), status = if (is.null(status)) 0L else status)
}
Summary <- function(partial = FALSE, out = outDir) {
  Script("ml-summary.R", c(file.path(root, "cet"), rbml, rb, bfFile, out), partial)
}
Says <- function(res, pattern) any(grepl(pattern, res$out))

res <- Summary()
anchor <- file.path(outDir, "anchor.txt")
Check(res$status == 0L && file.exists(file.path(outDir, "common-footing.csv")), "a complete RevBayes ladder is summarized")
if (res$status != 0L) cat(utils::tail(res$out, 5), sep = "\n")
Check(Says(res, "CET chains: none") && Says(res, "predicted difference: none") &&
        !Says(res, "sample[s]? the full model"),
      "#181 F4: without CET chains no difference is predicted, and no model is claimed")

logs <- Sys.glob(file.path(rbml, "strict_run1", "output", "*_stone_*.log"))
invisible(file.rename(logs, paste0(logs, ".bak")))
for (partial in c(FALSE, TRUE)) {
  writeLines("earlier", anchor)
  res <- Summary(partial)
  Check(res$status != 0L && Says(res, "stones strict_run1: no log") && !length(list.files(outDir)),
        sprintf("#185 D3, D4: a ladder without stone logs is refused%s, and no earlier output is left",
                if (partial) " in a partial summary too" else ""))
}
stones <- Sys.glob(file.path(rbml, "strict_run1", "output", "*_pp_stone_*.out"))
invisible(file.rename(stones, paste0(stones, ".bak")))
Check(Summary()$status != 0L, "a run without stones stops a full summary")
res <- Summary(partial = TRUE)
est <- if (res$status == 0L) utils::read.csv(file.path(outDir, "ml-estimates.csv"))
Check(identical(unique(est$model), "ucln"), "#185 D3: a partial summary leaves out a run without stones, logs or not")

writeLines(FormatCharRecord(CharRecord()), file.path(dirname(bfFile), "char-model.txt"))
utils::write.csv(data.frame(from = character(), to = character(), logBF = numeric(), se = numeric(),
                            seReplicates = numeric()), bfFile, row.names = FALSE)
Check(Summary(partial = TRUE, out = dirname(bfFile))$status == 0L,
      "an output folder that holds the bridges keeps combine's char-model.txt")
# Another combine's record stays as it was, whether the summary runs or is refused (#187)
other <- file.path(root, "other")
dir.create(other)
invisible(file.copy(bfFile, other))
otherModel <- file.path(other, "char-model.txt")
writeLines("another model", otherModel)
Check(Summary(partial = TRUE, out = other)$status == 0L && identical(readLines(otherModel), "another model"),
      "a summary leaves the char-model.txt of another combine")
invisible(file.rename(paste0(stones, ".bak"), stones))
res <- Summary(out = other)
Check(res$status != 0L && Says(res, "stones strict_run1: no log") && file.exists(otherModel) &&
        identical(readLines(otherModel), "another model"),
      "and so does a refused one")

old <- file.path(rb, "ucln_run1", "output", "penguins_morph_ucln_run1.log")
x <- utils::read.delim(old)
WriteTab(x[, names(x) != "alpha_morph"], old)
stage1 <- file.path(root, "stage1")
res <- Script("stage1-results.R", c(file.path(root, "cet"), rb, stage1))
Check(res$status != 0L && Says(res, "ucln_run1: no alpha_morph") && !file.exists(file.path(stage1, "char-model.txt")),
      "#185 D4: stage1-results.R checks the comparator before it writes char-model.txt")
if (!Says(res, "ucln_run1: no alpha_morph")) cat(utils::tail(res$out, 5), sep = "\n")
# A segment after the checkpoint's counts only if the segment cap reads it (#187)
capped <- file.path(root, "capped", "b0g0_run1")
dir.create(capped, recursive = TRUE)
for (k in 1:2) utils::write.csv(data.frame(iteration = k), file.path(capped, sprintf("seg%04d_samples.csv", k)))
saveRDS(c(list(segment = 1L), CharRecord()), file.path(capped, "checkpoint.rds"))
Later <- function(cap) {
  Sys.setenv(CET_MAX_SEG = cap)
  on.exit(Sys.unsetenv("CET_MAX_SEG"))
  res <- Script("stage1-results.R", c(dirname(capped), rb, stage1))
  stopifnot(Says(res, "ucln_run1: no alpha_morph"))
  Says(res, "b0g0_run1: segment\\(s\\) 2 after the checkpoint's \\(1\\)")
}
Check(Later("") && !Later("1"), "stage1-results.R refuses a later segment, unless the segment cap leaves it out")
unlink(root, recursive = TRUE)
if (length(fail)) stop("check-ml-summary.R FAILED: ", paste(fail, collapse = "; "))
cat("check-ml-summary.R: all checks passed\n")
