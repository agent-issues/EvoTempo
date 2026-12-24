# Stored states are checked against the bins of the model they are scored on
brPhylo <- structure(
  list(
    edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                 c(9, 4), c(9, 5)),
    edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
    tip.label = c("a", "b", "f", "c", "d"), Nnode = 4, root.edge = 0.6
  ),
  class = "phylo"
)
brTree <- TempoTree(brPhylo)
brPar <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.3, s = 1)
BrSet <- function(tree, nBin, start = "root") {
  model <- DCETModel(nBin = nBin, start = start)
  tree <- .ForModel(tree, model)
  .AddSlices(tree, .Precompute(tree, brPar, model), 4)
}
WithEngineB <- function(engine, expr) {
  old <- options(EvoTempo.engine = engine)
  on.exit(options(old))
  expr
}

test_that("A state from a finer grid stops cleanly in both engines", {
  set51 <- BrSet(brTree, 51)
  set26 <- BrSet(brTree, 26)
  set.seed(1)
  d <- .SampleTree(brTree, set51, .Messages(brTree, set51))
  expect_gt(max(d$bin), 26)
  for (engine in c("cpp", "R")) {
    WithEngineB(engine, {
      expect_error(.LogAugmented(brTree, set26, d$paths, d$bin),
                   "Bin [0-9]+ out of range for a model with K = 26 bins")
      expect_error(.CharacterLengths(brTree, set26$grid$x, d$paths, 1, 1),
                   "out of range for a model with K = 26")
      expect_true(is.finite(.LogAugmented(brTree, set51, d$paths, d$bin)))
    })
  }
  # Node bins alone, with paths that fit
  one <- lapply(d$paths, function(p) {
    if (!is.null(p)) list(t = numeric(0), k = 1L)
  })
  bin <- rep(1L, length(d$bin))
  for (engine in c("cpp", "R")) {
    WithEngineB(engine, {
      expect_true(is.finite(.LogAugmented(brTree, set26, one, bin)))
      for (v in c(2L, 6L, 7L)) {
        bad <- bin
        bad[v] <- 27L
        expect_error(.LogAugmented(brTree, set26, one, bad), "K = 26")
      }
      expect_error(.LogAugmented(brTree, set26, one, replace(bin, 1, NA)),
                   "out of range")
    })
  }
  expect_error(.LogAugmentedCpp(brTree, set26, one, bin[-1]),
               "one bin per node")
  # The origin bin, which no node carries
  oTree <- .ForModel(brTree, DCETModel(nBin = 26, start = "origin"))
  oSet <- BrSet(brTree, 26, "origin")
  oOne <- c(one, list(NULL))
  oOne[[oTree$root]] <- list(t = numeric(0), k = 1L)
  for (engine in c("cpp", "R")) {
    WithEngineB(engine, {
      expect_true(is.finite(.LogAugmented(oTree, oSet, oOne, c(bin, 1L))))
      expect_error(.LogAugmented(oTree, oSet, oOne, c(bin, 27L)), "Bin 27 ")
      expect_error(.LogAugmented(oTree, oSet, oOne, c(bin, NA)), "out of range")
      ragged <- oOne
      ragged[[1]]$k <- c(1L, 1L)
      expect_error(.LogAugmented(oTree, oSet, ragged, c(bin, 1L)),
                   "one more bin than jump times")
      expect_error(.CharacterLengths(oTree, oSet$grid$x, ragged, 1, 1),
                   "one more bin than jump times")
    })
  }
})

test_that("The C++ kernels check the bins of stored paths", {
  set <- BrSet(brTree, 11)
  set.seed(2)
  d <- .SampleTree(brTree, set, .Messages(brTree, set))
  far <- d$paths
  far[[1]]$k[[1]] <- 12L
  pc <- .Pieces(brTree, set, 1)
  expect_error(.PathWeightCpp(set, pc, far[[1]]), "K = 11")
  expect_error(.LogWeightCpp(brTree, set, far, 1L), "K = 11")
  expect_error(.LogPathExactCpp(brTree, set, 1L, far[[1]]), "K = 11")
  expect_error(.LogBridgesCpp(brTree, set, 1L, far), "K = 11")
  expect_error(.LogTipQCpp(brTree, set, 1L, far[[1]]), "K = 11")
  ragged <- d$paths[[1]]
  ragged$t <- c(ragged$t, 0.5)
  expect_error(.PathWeightCpp(set, pc, ragged), "one more bin than jump times")
  expect_error(.PathWeightCpp(set, pc, list(k = 1L)), "'t'")
  expect_error(.PathWeightCpp(set, pc, list(1L)), "")
  expect_error(.PathWeightCpp(set, pc, "path"), "")
  expect_error(.BridgeCpp(set, 1L, 0.1, 0L, 1L), "Bin 0 out of range")
  expect_error(.BridgeCpp(set, 1L, 0.1, 1L, 12L), "Bin 12 out of range")
  expect_error(.SampleBranchCpp(set, pc, NULL, 1L, NA_integer_), "K = 11")
  expect_error(.SampleBranchCpp(set, pc, NULL, 1L, 0L), "Bin 0 out of range")
  bad <- d$bin
  bad[[1]] <- 0L
  expect_error(.DrawBridgesCpp(brTree, set, 1L, bad, d$paths),
               "Bin 0 out of range")
  expect_error(.DrawBridgesCpp(brTree, set, 1L, d$bin[1:3], d$paths),
               "one bin per node")
})

test_that("Messages at the origin must match the model", {
  oTree <- .ForModel(brTree, DCETModel(nBin = 11, start = "origin"))
  set <- BrSet(brTree, 11, "origin")
  msg <- .Messages(oTree, set)
  msg$top <- msg$top[-1]
  expect_error(.SampleTreeCpp(oTree, set, msg),
               "do not match the tree and the model")
})

test_that("An origin tree needs the message at the origin (#151)", {
  oTree <- .ForModel(brTree, DCETModel(nBin = 11, start = "origin"))
  set <- BrSet(brTree, 11, "origin")
  msg <- .Messages(oTree, set)
  noTop <- msg
  noTop$top <- NULL
  set.seed(3)
  d <- .SampleTree(oTree, set, msg)
  for (engine in c("cpp", "R")) {
    WithEngineB(engine, {
      expect_error(.SampleTree(oTree, set, noTop), "need `top`, the message at")
      for (v in c(0L, 10L)) {
        expect_error(.SampleClade(oTree, set, msg, d$paths, d$bin, v, 1L),
                     paste0("^Node ", v, " out of range$"))
      }
    })
  }
})

test_that("Both engines check bins with the same messages (#151)", {
  tr <- brTree
  set <- BrSet(tr, 11)
  msg <- .Messages(tr, set)
  set.seed(2)
  d <- .SampleTree(tr, set, msg)
  p <- d$paths
  b <- d$bin
  pc <- .Pieces(tr, set, 1)
  beta <- msg$beta[[1]]
  far <- p
  far[[1]]$k[[1]] <- 12L
  ragged <- p
  ragged[[1]]$t <- c(ragged[[1]]$t, 0.5)
  frac <- p
  frac[[1]]$k[[1]] <- 2.5
  ones <- rep(1, 11)
  kids <- c(4L, 5L)
  Oor <- function(k) paste0("^Bin ", k, " out of range for a model with K = 11")
  Frac <- function(k) paste0("^Bin ", k, " is not a whole number$")
  shape <- "^A path needs one more bin than jump times$"
  perNode <- "^Need one bin per node$"
  cases <- list(
    list(quote(.Bridge(set, 1L, 0.1, 0L, 1L)), Oor(0)),
    list(quote(.Bridge(set, 1L, 0.1, 1L, 12L)), Oor(12)),
    list(quote(.Bridge(set, 1L, 0.1, 1.5, 1L)), Frac(1.5)),
    list(quote(.SliceRow(set, 1L, 0.1, 12L)), Oor(12)),
    list(quote(.SliceCol(set, 1L, 0.1, 0L)), Oor(0)),
    list(quote(.SampleBranch(set, pc, NULL, 1L, 12L)), Oor(12)),
    list(quote(.SampleBranch(set, pc, NULL, 12L, 0L)), Oor(0)),
    list(quote(.SampleBranch(set, pc, beta, 12L)), Oor(12)),
    list(quote(.SampleBranch(set, pc, beta, 1.5)), Frac(1.5)),
    list(quote(.SampleBranch(set, pc, NULL, 1L, NA_integer_)), Oor(NA)),
    list(quote(.SampleTip(tr, set, 1L, 12L)), Oor(12)),
    list(quote(.SampleClade(tr, set, msg, p, b, 7L, 12L)), Oor(12)),
    list(quote(.SampleClade(tr, set, msg, p, replace(b, 2, 0.5), 7L, 1L)),
         Frac(0.5)),
    list(quote(.LogTransferRow(set, pc, 12L)), Oor(12)),
    list(quote(.LogTransferCol(set, pc, 0L)), Oor(0)),
    list(quote(.PathWeight(set, pc, far[[1]])), Oor(12)),
    list(quote(.PathWeight(set, pc, ragged[[1]])), shape),
    list(quote(.PathWeight(set, pc, frac[[1]])), Frac(2.5)),
    list(quote(.LogWeight(tr, set, NULL, far, 1L)), Oor(12)),
    list(quote(.LogPathExact(tr, set, 1L, far[[1]])), Oor(12)),
    list(quote(.LogPathExact(tr, set, 1L, ragged[[1]])), shape),
    list(quote(.LogBridges(tr, set, 1L, far)), Oor(12)),
    list(quote(.LogTipQ(tr, set, 1L, far[[1]])), Oor(12)),
    list(quote(.TipLogWeights(tr, set, 1L, 12L)), Oor(12)),
    list(quote(.DrawTip(tr, set, 1L, 0L)), Oor(0)),
    list(quote(.NodeLogWeights(tr, set, 9L, ones, 12L, kids, c(1, NA))),
         Oor(12)),
    list(quote(.NodeLogWeights(tr, set, 9L, ones, 1L, kids, c(NA, 12))),
         Oor(12)),
    list(quote(.NodeLogWeights(tr, set, 9L, ones, 1L, kids, c(1.5, NA))),
         Frac(1.5)),
    list(quote(.DrawBridges(tr, set, 1L, replace(b, 1, 0L), p)), Oor(0)),
    list(quote(.DrawBridges(tr, set, 1L, b[1:3], p)), perNode),
    list(quote(.DrawBridges(tr, set, 1L, replace(b, 4, 1.5), p)), Frac(1.5)),
    list(quote(.LogAugmented(tr, set, p, b[1:3])), perNode),
    list(quote(.LogAugmented(tr, set, p, replace(b, 2, 2.5))), Frac(2.5)),
    list(quote(.LogAugmented(tr, set, frac, b)), Frac(2.5)),
    list(quote(.LogAugmented(tr, set, p, replace(b, 2, NA))), Oor(NA))
  )
  for (case in cases) {
    for (engine in c("cpp", "R")) {
      what <- paste(engine, deparse(case[[1]]))
      WithEngineB(engine, expect_error(eval(case[[1]]), case[[2]], info = what))
    }
  }
  # Bins that are not finite whole numbers in integer range, or not one value
  single <- "^A bin must be a single value$"
  numbers <- "^Bins must be numbers$"
  edge <- list(
    list(quote(.Bridge(set, 1L, 0.1, Inf, 1L)), "^Bin Inf out of range$"),
    list(quote(.Bridge(set, 1L, 0.1, 1L, -Inf)), "^Bin -Inf out of range$"),
    list(quote(.Bridge(set, 1L, 0.1, 1e10, 1L)), "^Bin 10000000000 out of"),
    list(quote(.Bridge(set, 1L, 0.1, -3e9, 1L)), "^Bin -3000000000 out of"),
    list(quote(.Bridge(set, 1L, 0.1, TRUE, 1L)), numbers),
    list(quote(.Bridge(set, 1L, 0.1, "3", 1L)), numbers),
    list(quote(.Bridge(set, 1L, 0.1, NULL, 1L)), single),
    list(quote(.Bridge(set, 1L, 0.1, 1:2, 1L)), single),
    list(quote(.SampleBranch(set, pc, NULL, TRUE)), numbers),
    list(quote(.SampleBranch(set, pc, NULL, 1L, 1:2)), single),
    list(quote(.LogTransferRow(set, pc, NULL)), single),
    list(quote(.SampleClade(tr, set, msg, p, b, NA_integer_, 1L)),
         "^Node NA out of range$"),
    list(quote(.SampleClade(tr, set, msg, p, as.character(b), 7L, 1L)),
         numbers),
    list(quote(.LogAugmented(tr, set, p, replace(as.double(b), 2, Inf))),
         "^Bin Inf out of range$"),
    list(quote(.LogAugmented(tr, set, p, as.character(b))), numbers),
    list(quote(.LogAugmented(tr, set, p, NULL)), perNode),
    list(quote(.LogAugmented(tr, set, p, c(2.5, 1e10, b[-(1:2)]))), Frac(2.5)),
    list(quote(.LogAugmented(tr, set, p, c(1e10, 2.5, b[-(1:2)]))),
         "^Bin 10000000000 out of range$")
  )
  for (case in edge) {
    for (engine in c("cpp", "R")) {
      what <- paste(engine, deparse(case[[1]]))
      WithEngineB(engine, expect_error(eval(case[[1]]), case[[2]], info = what))
    }
  }
  # Whole numbers stored as doubles are bins
  dbl <- lapply(p, function(x) {
    if (!is.null(x)) list(t = x$t, k = as.double(x$k))
  })
  nodes <- .PathNodes(tr)
  for (engine in c("cpp", "R")) {
    WithEngineB(engine, {
      expect_identical(.LogAugmented(tr, set, p, as.double(b)),
                       .LogAugmented(tr, set, p, b))
      expect_identical(.LogWeight(tr, set, NULL, dbl, nodes),
                       .LogWeight(tr, set, NULL, p, nodes))
    })
  }
})

test_that("Neither engine reads the bin of a sampled-ancestor tip (#151)", {
  set <- BrSet(brTree, 11)
  set.seed(4)
  d <- .SampleTree(brTree, set, .Messages(brTree, set))
  expect_identical(brTree$tipType[[3]], "ancestor")
  ref <- WithEngineB("cpp", .LogAugmented(brTree, set, d$paths, d$bin))
  for (engine in c("cpp", "R")) {
    for (b in c(0L, 99L)) {
      bin <- replace(d$bin, 3, b)
      value <- WithEngineB(engine, .LogAugmented(brTree, set, d$paths, bin))
      expect_equal(value, ref, tolerance = 1e-10)
    }
  }
})

test_that("LogAugAt() scores only an infeasible state as -Inf (#151)", {
  infeasible <- FALSE
  stub <- new.env()
  stub$.Precompute <- function(tree, par, model) NULL
  stub$.LogAugmented <- function(tree, set, paths, bin) {
    if (infeasible) .Infeasible("ODE solver failed")
    if (is.null(bin)) stop("Bin 27 out of range for a model with K = 26 bins")
    -12.5
  }
  IsDef <- function(e) {
    is.call(e) && identical(e[[1]], as.name("<-")) &&
      identical(e[[2]], as.name("LogAugAt"))
  }
  for (dataset in c("penguins", "trilobites", "hymenoptera")) {
    file <- test_path("..", "..", "data-raw", "empirical", dataset, "cet",
                      "bayes-factors.R")
    skip_if_not(file.exists(file), "data-raw is not in the built package")
    def <- Filter(IsDef, as.list(parse(file, keep.source = FALSE)))
    expect_length(def, 1)
    env <- new.env(parent = asNamespace("EvoTempo"))
    env$.ns <- stub
    env$CetModel <- function(beta, gamma) list(beta = beta, gamma = gamma)
    eval(def[[1]], env)
    infeasible <- FALSE
    expect_identical(env$LogAugAt(list(bin = 1L), 0, 1), -12.5, info = dataset)
    expect_error(env$LogAugAt(list(bin = NULL), 0, 1), "Bin 27 out of range",
                 info = dataset)
    infeasible <- TRUE
    expect_identical(env$LogAugAt(list(bin = 1L), 0, 1), -Inf, info = dataset)
  }
})
