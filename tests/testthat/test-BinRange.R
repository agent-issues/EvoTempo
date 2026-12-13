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
