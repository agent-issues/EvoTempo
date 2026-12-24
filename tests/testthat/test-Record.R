# `record` and TempoPhylo() (#48; dev/plans/record-state.md)
recPhylo <- structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9), c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4, root.edge = 0.6),
  class = "phylo"
)
recTree <- TempoTree(recPhylo)
recModel <- DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7, start = "origin")
recPriors <- TempoPriors()[c("lambda", "mu")]
RecRun <- function(...) {
  set.seed(8)
  TempoMCMC(
    recTree, recModel, oraclePar, recPriors, nIter = 40, burnin = 20, thin = 2,
    nSlice = 4, characters = oracleChars,
    moves = c(node = 2, tip = 1, branch = 1, shift = 1, nodeAge = 2, slide = 2,
              fnpr = 2, saJump = 2), ...
  )
}

test_that("Recording does not alter the chain", {
  for (bad in list("tree", TempoPhylo, function() 1)) {
    expect_error(RecRun(record = bad), "must be a function")
  }
  expect_length(RecRun(record = list)$records, 20)
  ref <- RecRun()
  after <- stats::runif(1)
  calls <- integer(0)
  run <- RecRun(record = function(state, i) {
    calls <<- c(calls, i)
    if (i %in% c(2, 20)) NULL else stats::runif(3)
  })
  expect_identical(stats::runif(1), after)
  expect_identical(run[names(ref)], ref)
  expect_identical(setdiff(names(run), names(ref)), "records")
  expect_equal(calls, 1:20)
  expect_length(run$records, 20)
  expect_null(run$records[[2]])
  expect_null(run$records[[20]])
  expect_length(run$records[[19]], 3)
})

test_that("Scoring characters while recording leaves the chain's alone", {
  withr::local_envvar(EVOTEMPO_CACHE_CHECK = "1")
  dimnames(oracleChars) <- list(recPhylo$tip.label, NULL)
  all <- MkCharacters(oracleChars, nState = 2)
  some <- MkCharacters(oracleChars[, 1:2], nState = 2)
  Run <- function(...) {
    set.seed(8)
    TempoMCMC(recTree, recModel, oraclePar, recPriors, nIter = 7, thin = 2,
              nSlice = 4, characters = all, ...)
  }
  ref <- Run()
  lengths <- rep(0.3, 9)
  turned <- recPhylo
  turned$tip.label <- rev(turned$tip.label)
  run <- Run(record = function(state, i) {
    out <- c(MkLikelihood(TempoTree(turned), some, lengths),
             MkLikelihood(state$tree, some, lengths))
    options(EvoTempo.engine = "R")
    out
  })
  expect_identical(run[names(ref)], ref)
  expect_length(run$records, 3)
  expect_equal(run$records[[3]],
               c(MkLikelihood(TempoTree(turned), some, lengths, engine = "R"),
                 MkLikelihood(run$state$tree, some, lengths, engine = "R")))
})

test_that("Records are the states sampled", {
  for (nChain in 1:2) {
    run <- RecRun(record = function(state, i) state, nChain = nChain)
    expect_named(run$records[[1]], c("tree", "par", "paths", "bin"))
    expect_identical(run$records[[20]], run$state[names(run$records[[1]])])
    trees <- lapply(run$records, `[[`, "tree")
    expect_gt(length(unique(lapply(trees, `[[`, "parent"))), 1)
    expect_equal(
      vapply(run$records, function(state) {
        tree <- state$tree
        set <- .Precompute(tree, state$par, recModel)
        lengths <- .CharacterLengths(tree, set$grid$x, state$paths, state$par$rate, 1)
        c(state$par$lambda, state$bin[[tree$root]], .TreeStats(tree)[["treeLength"]],
          .LogAugmented(tree, set, state$paths, state$bin) +
            MkLikelihood(tree, oracleChars, lengths) + .LogPrior(state$par, recPriors))
      }, numeric(4)),
      t(as.matrix(run$samples[c("lambda", "rootBin", "treeLength", "logPost")])),
      tolerance = 1e-4, ignore_attr = TRUE
    )
  }
})

test_that("TempoPhylo() reverses TempoTree()", {
  expect_error(TempoPhylo(recPhylo), "must be a TempoTree")
  expect_identical(TempoPhylo(recTree)$root.edge, 0.6)
  expect_null(TempoPhylo(oracleTree)$root.edge)
  trees <- RecRun(record = function(state, i) state$tree)$records
  for (tree in c(trees, list(recTree))) {
    phylo <- TempoPhylo(tree)
    # The root is the first internal node, and parents precede their children
    expect_identical(phylo$edge[[1]], 6L)
    expect_type(phylo$Nnode, "integer")
    expect_identical(attr(phylo, "order"), "cladewise")
    internal <- phylo$edge[phylo$edge[, 2] > 5, , drop = FALSE]
    expect_true(all(internal[, 1] < internal[, 2]))
    # Branch lengths alone give the ages, as d is extant
    expect_equal(phylo$edge.length,
                 tree$age[attr(phylo, "node")][phylo$edge[, 1]] -
                   tree$age[attr(phylo, "node")][phylo$edge[, 2]])
    bare <- phylo
    attributes(bare)[c("nodeTime", "tipType", "node")] <- NULL
    back <- TempoTree(phylo, present = 0)
    expect_equal(TempoTree(bare)$age, back$age)
    expect_identical(attr(phylo, "tipType"), tree$tipType)
    expect_identical(back$age, tree$age[attr(phylo, "node")])
    expect_identical(back$age[1:5], tree$age[1:5])
    # Each tip hangs from a node of the same age, and that from another
    Above <- function(tr) {
      up <- tr$parent[1:5]
      cbind(tr$age[up], tr$age[tr$parent[up]])
    }
    expect_identical(Above(back), Above(tree))
    expect_identical(back[c("tipType", "stem", "tipLabel")],
                     tree[c("tipType", "stem", "tipLabel")])
    expect_equal(FBDTreeLikelihood(back, 0.5, 0.2, 0.1, start = "origin"),
                 FBDTreeLikelihood(tree, 0.5, 0.2, 0.1, start = "origin"))
  }
})
