# Helpers of the penguin common-footing summary (data-raw; review of #111).
# data-raw is not in the built package, so these run only from the source tree.
LoadMlHelpers <- function() {
  f <- test_path("..", "..", "data-raw", "empirical", "penguins", "cet", "ml-helpers.R")
  skip_if_not(file.exists(f))
  env <- new.env()
  sys.source(f, envir = env)
  env
}

test_that("CetPooledSe() is sd / sqrt(n) over replicates, floored at the estimator SE", {
  env <- LoadMlHelpers()
  # The four CET (0, 0) replicates of the #111 summary; the formula it replaced,
  # sqrt(se^2 + sd^2 / 2), gave 0.670 here (R111-1)
  reps <- c(-1753.2563, -1751.2199, -1751.6697, -1752.5823)
  expect_equal(env$CetPooledSe(0.179, reps), sd(reps) / 2)
  expect_lt(env$CetPooledSe(0.179, reps), 0.5)
  # The SE shrinks with more replicates
  expect_equal(env$CetPooledSe(0.1, c(reps, reps)), sd(c(reps, reps)) / sqrt(8))
  expect_equal(env$CetPooledSe(0.9, reps), 0.9)
  # One replicate: the estimator SE, not NA (R111-9)
  expect_equal(env$CetPooledSe(0.37, reps[1]), 0.37)
  expect_equal(env$CetPooledSe(0.37, c(reps[1], NA)), 0.37)
})

test_that("PoolProportion() weights mean and SE alike", {
  env <- LoadMlHelpers()
  p <- c(0.1, 0.2, 0.3, 0.2)
  expect_equal(env$PoolProportion(p, rep(10, 4)), c(p = mean(p), se = sd(p) / 2))
  w <- env$PoolProportion(c(0.1, 0.3), c(300, 100))
  expect_equal(w[["p"]], 0.15)
  expect_equal(w[["se"]], sqrt(2 * (0.75^2 * 0.05^2 + 0.25^2 * 0.15^2)))
  expect_true(is.na(env$PoolProportion(0.2, 5)[["se"]]))
})

test_that("CetLadderProblems() flags missing rungs, powers and chains", {
  env <- LoadMlHelpers()
  powers <- (0:3 / 4)^5
  Chains <- function(cell = "b0g0", reps = 1:2) {
    x <- expand.grid(power = c(powers, 1), rep = reps)
    data.frame(cell = cell, power = x$power, rep = x$rep, exists = TRUE, complete = TRUE)
  }
  ok <- Chains()
  expect_identical(env$CetLadderProblems(ok, powers), character())
  noTop <- ok[ok$power != 1, ]
  expect_match(env$CetLadderProblems(noTop, powers), "no t = 1 rung")
  gap <- ok[!(ok$rep == 2 & ok$power == powers[3]), ]
  expect_match(env$CetLadderProblems(gap, powers), "rep 2: 1 of 4 powers missing")
  dangling <- ok; dangling$exists[nrow(ok)] <- FALSE
  expect_match(env$CetLadderProblems(dangling, powers), "dangling")
  partial <- ok; partial$complete[2] <- FALSE
  expect_match(env$CetLadderProblems(partial, powers), "rep 1 power .* not complete")
})

test_that("EvenPowers() keeps t = 1 when a power is missing", {
  env <- LoadMlHelpers()
  powers <- (0:3 / 4)^5
  expect_identical(env$EvenPowers(c(powers, 1), powers), c(TRUE, FALSE, TRUE, FALSE, TRUE))
  expect_identical(env$EvenPowers(c(powers[-2], 1), powers), c(TRUE, TRUE, FALSE, TRUE))
})

test_that("TreeRootSA() and ChainRootSADraws() find a sampled ancestor at the root (#175)", {
  skip_if_not_installed("ape")
  env <- LoadMlHelpers()
  withRoot <- ape::read.tree(text = "(f:0,(a:1,b:1):2);")
  inside <- ape::read.tree(text = "(c:3,((f:0,a:1):1,b:2):1);")
  expect_true(env$TreeRootSA(withRoot))
  expect_false(env$TreeRootSA(inside))
  d <- withr::local_tempdir()
  writeLines(c(ape::write.tree(withRoot), ape::write.tree(inside)), file.path(d, "seg0001_trees.nwk"))
  writeLines(ape::write.tree(inside), file.path(d, "seg0002_trees.nwk"))
  expect_equal(suppressMessages(env$ChainRootSADraws(d)), c(n = 3, rootSA = 1))
  expect_equal(env$ChainRootSADraws(withr::local_tempdir()), c(n = 0, rootSA = 0))
  # nAncestor confirms the zero-length tips; a fossil on a branch written as 0
  # (6 decimals, #177 review D2) does not count
  writeLines(c("\"nAncestor\"", "1", "1"), file.path(d, "seg0001_samples.csv"))
  writeLines(c("\"nAncestor\"", "1"), file.path(d, "seg0002_samples.csv"))
  expect_equal(env$ChainRootSADraws(d), c(n = 3, rootSA = 1))
  rounded <- ape::read.tree(text = "(f:0.000000,((a:1,b:1):1,(g:0,c:1):1):1);")
  expect_true(env$TreeRootSA(rounded))
  expect_equal(env$TreeZeroTips(rounded), 2)
  writeLines(ape::write.tree(rounded), file.path(d, "seg0001_trees.nwk"))
  writeLines(c("\"nAncestor\"", "1"), file.path(d, "seg0001_samples.csv"))
  expect_equal(env$ChainRootSADraws(d), c(n = 2, rootSA = 0))
  # Without samples, trees are counted unchecked, with a message
  unlink(file.path(d, "seg0001_samples.csv"))
  expect_message(r <- env$ChainRootSADraws(d), "unchecked")
  expect_equal(r, c(n = 2, rootSA = 1))
})

test_that("CetRestricted() takes the model from the record, else the override, else the trees (#175)", {
  env <- LoadMlHelpers()
  root <- withr::local_tempdir()
  nRoot <- list()
  Chain <- function(name, ckp, rootSA = 0) {
    d <- file.path(root, name)
    dir.create(d)
    if (!is.null(ckp)) saveRDS(ckp, file.path(d, "checkpoint.rds"))
    nRoot[[d]] <<- rootSA
    d
  }
  Draws <- function(d) c(n = 100, rootSA = nRoot[[d]])
  old <- Chain("old", list(segment = 1L))                 # unrecorded, no root SA
  oldFull <- Chain("oldFull", list(segment = 1L), 40)     # unrecorded, root SA seen
  full <- Chain("full", list(rootSA = TRUE), 30)
  restr <- Chain("restr", list(rootSA = FALSE))
  restrBad <- Chain("restrBad", list(rootSA = FALSE), 2)
  none <- Chain("none", NULL)
  expect_identical(env$ChainRootSA(old), NA)              # a missing field is no record
  expect_false(env$ChainRootSA(restr))
  expect_true(env$ChainRootSA(full))
  expect_identical(env$ChainRootSA(none), NA)
  expect_identical(env$CetRestricted(character(0)), NA)
  CR <- function(...) suppressMessages(env$CetRestricted(..., draws = Draws))
  expect_true(CR(c(old, restr)))
  expect_false(CR(c(full, oldFull)))                      # trees decide an unrecorded chain
  expect_error(CR(c(restr, full)), "mix")
  expect_error(CR(c(old, oldFull)), "mix")
  expect_error(CR(restrBad), "have trees with one")
  expect_error(CR(oldFull, "restricted"), "have trees with one")
  # The override decides unrecorded chains and must agree with the record
  expect_false(CR(c(full, old), "full"))
  expect_error(CR(c(full, old), "restricted"), "contradicts")
  expect_error(CR(old, "maybe"), "must be")
  # Strict mode (trilobites): no tree with the state is no evidence
  expect_error(CR(old, inferRestricted = FALSE), "override")
  expect_true(CR(old, "restricted", inferRestricted = FALSE))
  expect_false(CR(oldFull, inferRestricted = FALSE))
  expect_message(env$CetRestricted(old, draws = Draws), "decided from their trees")
})

test_that("RootSAAllowed() reports the installed build and passes on other errors (#175)", {
  env <- LoadMlHelpers()
  skip_if_not_installed("EvoTempo")
  ns <- asNamespace("EvoTempo")
  expect_type(env$RootSAAllowed(), "logical")
  expect_length(env$RootSAAllowed(), 1L)
  local_mocked_bindings(.NoRootAncestor = function(tt) stop("The samplers do not support a sampled ancestor at the root"),
                        .package = "EvoTempo")
  expect_false(env$RootSAAllowed())
  local_mocked_bindings(.NoRootAncestor = function(tt) stop("something else"), .package = "EvoTempo")
  expect_error(env$RootSAAllowed(), "something else")
})

# A data folder with the two character files, and chains with given checkpoints
CharFixture <- function(env) {
  root <- withr::local_tempdir(.local_envir = parent.frame())
  writeLines(c("taxon,c1", "a,0", "b,{01}"), file.path(root, "characters.csv"))
  writeLines(c("character,nState", "1,3"), file.path(root, "partitions.csv"))
  now <- env$CharRecord(env$CharModelTag(4L), root)
  Chain <- function(name, ckp, samples = TRUE) {
    d <- file.path(root, name)
    dir.create(d)
    if (samples) writeLines("logPost", file.path(d, "seg0001_samples.csv"))
    if (!is.null(ckp)) saveRDS(ckp, file.path(d, "checkpoint.rds"))
    d
  }
  list(root = root, now = now, Chain = Chain)
}

test_that("CharModelOf() and CharRecordDiff() tell models and data files apart (#47)", {
  env <- LoadMlHelpers()
  fx <- CharFixture(env)
  now <- fx$now
  expect_match(env$CharModelOf(list(segment = 1L)), "before #47")
  expect_identical(env$CharModelOf(now), env$CharModelTag(4L))
  expect_match(env$CharModelTag(4L), "Gamma(4) rates", fixed = TRUE)
  expect_match(env$CharModelTag(1L), "equal rates")
  expect_length(env$CharRecordDiff(now, now), 0)
  # A checkpoint with the model but no md5 is refused too
  expect_match(env$CharRecordDiff(now["charModel"], now), "no md5 of (characters|partitions).csv")
  expect_length(env$CharRecordDiff(list(), now), 3)
  # One cell changed
  writeLines(c("taxon,c1", "a,1", "b,{01}"), file.path(fx$root, "characters.csv"))
  after <- env$CharRecord(env$CharModelTag(4L), fx$root)
  expect_match(env$CharRecordDiff(now, after), "^characters.csv md5:")
  expect_error(env$DataMd5("absent.csv", fx$root), "no file")
})

test_that("CharModelProblems() refuses other models, other data and missing checkpoints (#47)", {
  env <- LoadMlHelpers()
  fx <- CharFixture(env)
  now <- fx$now
  good <- fx$Chain("new_run1", now)
  old <- fx$Chain("old_run1", list(segment = 1L))
  equal <- fx$Chain("equal_run1", modifyList(now, list(charModel = env$CharModelTag(1L))))
  bare <- fx$Chain("bare_run1", NULL)
  empty <- fx$Chain("empty_run1", NULL, samples = FALSE)
  expect_null(env$CharModelProblems(character(), now))
  # A chain without samples contributes nothing to a summary
  expect_null(env$CharModelProblems(c(good, empty), now))
  expect_match(env$CharModelProblems(c(good, bare), now), "bare_run1: no checkpoint", all = FALSE)
  mix <- env$CharModelProblems(c(good, old), now)
  expect_match(mix[[1]], "1 of 2")
  expect_match(mix[[2]], "old_run1: character model 'Mk, ambiguous cells unknown")
  # Not only a mix: a root of one other model is refused and named
  expect_match(env$CharModelProblems(old, now), "old_run1: .*before #47", all = FALSE)
  expect_match(env$CharModelProblems(equal, now), "equal_run1: character model .*equal rates", all = FALSE)
  expect_error(env$StopOnProblems("x.R", mix), "x.R: 1 of 2")
  expect_null(env$StopOnProblems("x.R", NULL))
})

test_that("CharModelProblems() refuses segments after the checkpoint's (#185)", {
  env <- LoadMlHelpers()
  fx <- CharFixture(env)
  d <- fx$Chain("b0g0_run1", c(list(segment = 1L), fx$now))
  expect_null(env$CharModelProblems(d, fx$now))
  file.create(file.path(d, sprintf("seg%04d_samples.csv", c(3, 2, 12))))
  expect_match(env$CharModelProblems(d, fx$now),
               "b0g0_run1: segment\\(s\\) 2, 3, 12 after the checkpoint's \\(1\\)", all = FALSE)
  # Under a segment cap, only the segments read count
  expect_match(env$CharModelProblems(d, fx$now, cap = function(label) 2L), "segment\\(s\\) 2 after", all = FALSE)
  expect_null(env$CharModelProblems(d, fx$now, cap = function(label) if (label == "b0g0_run1") 1L else 0L))
  saveRDS(c(list(segment = 12L), fx$now), file.path(d, "checkpoint.rds"))
  expect_null(env$CharModelProblems(d, fx$now))
  # A checkpoint without a segment number cannot be checked
  saveRDS(fx$now, file.path(d, "checkpoint.rds"))
  expect_null(env$CharModelProblems(d, fx$now))
})

test_that("RbModelProblems() refuses RevBayes output from before #47", {
  env <- LoadMlHelpers()
  fx <- CharFixture(env)
  Log <- function(name, header) {
    f <- file.path(fx$root, name)
    writeLines(paste(header, collapse = "\t"), f)
    f
  }
  new <- Log("new.log", c("Iteration", "alpha_morph", "lambda"))
  old <- Log("old.log", c("Iteration", "lambda"))
  expect_null(env$RbModelProblems(NULL, fx$now))
  expect_null(env$RbModelProblems(c(a = new), fx$now))
  expect_match(env$RbModelProblems(c(a = new, b = old), fx$now), "b: no alpha_morph", all = FALSE)
  expect_match(env$RbModelProblems(c(d = file.path(fx$root, "none.log")), fx$now), "d: no log", all = FALSE)
  equal <- env$CharRecord(env$CharModelTag(1L), fx$root)
  expect_match(env$RbModelProblems(c(a = new), equal), "equal-rates")
})

test_that("BridgeModelProblems() requires the record combine wrote (#47)", {
  env <- LoadMlHelpers()
  fx <- CharFixture(env)
  bf <- file.path(fx$root, "bayes-factors_mkvnone.csv")
  record <- file.path(fx$root, "char-model_mkvnone.txt")
  expect_match(env$BridgeModelProblems(bf, fx$now), "has no char-model_mkvnone.txt")
  writeLines(env$FormatCharRecord(fx$now), record)
  expect_null(env$BridgeModelProblems(bf, fx$now))
  writeLines(env$FormatCharRecord(env$CharRecord(env$CharModelTag(1L), fx$root)), record)
  expect_match(env$BridgeModelProblems(bf, fx$now), "another character model")
})
