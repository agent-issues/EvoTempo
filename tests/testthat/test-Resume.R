# Continuing a chain from its checkpoint (#48; dev/plans/resume-chain.md)
resTree <- TempoTree(structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9), c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4, root.edge = 0.6),
  class = "phylo"
))
resMoves <- c(tree = 1, node = 1.5, tip = 1, branch = 1, joint = 1, shift = 1,
              nodeAge = 1, fossilAge = 1, slide = 2, fnpr = 2, saJump = 2)

# Runs a chain of `sum(parts)` iterations in one call and in parts, with
# unrelated random numbers and a file between the parts, and compares them
ExpectSameChain <- function(parts, thin = 1, ...) {
  Keep <- function(state, i) list(i, state$tree$parent)
  Call <- function(nIter) {
    set.seed(21)
    suppressWarnings(TempoMCMC(..., nIter = nIter, thin = thin, nSlice = 4,
                               record = Keep))
  }
  whole <- Call(sum(parts))
  after <- stats::runif(2)
  file <- withr::local_tempfile(fileext = ".rds")
  runs <- list(Call(parts[[1]]))
  for (n in parts[-1]) {
    saveRDS(runs[[length(runs)]]$checkpoint, file)
    set.seed(99)
    runs <- c(runs, list(
      TempoMCMC(resume = readRDS(file), nIter = n, record = Keep)
    ))
  }
  expect_identical(stats::runif(2), after)
  Bind <- function(what) do.call(rbind, lapply(runs, `[[`, what))
  expect_identical(Bind("samples"), whole$samples)
  expect_identical(Bind("occupancy"), whole$occupancy)
  expect_identical(Bind("branchX"), whole$branchX)
  expect_identical(do.call(c, lapply(runs, `[[`, "records")), whole$records)
  last <- runs[[length(runs)]]
  expect_identical(last$state, whole$state)
  expect_identical(last$moves, whole$moves)
  expect_null(last$burninAcceptance)
  inner <- c("st", "tune", "mc3", "done", "seed")
  expect_identical(last$checkpoint[inner], whole$checkpoint[inner])
  # Rates are per call: weighted by iterations they give those of the whole,
  # for moves tried equally often in each iteration
  rates <- vapply(runs, `[[`, whole$acceptance, "acceptance")
  fixed <- names(whole$acceptance) != "node"
  expect_equal((rates %*% parts / sum(parts))[fixed, 1], whole$acceptance[fixed])
  if (!is.null(whole$swaps)) {
    swaps <- lapply(runs, function(run) run$swaps[c("tries", "accepted")])
    expect_identical(Reduce(`+`, swaps), whole$swaps[c("tries", "accepted")])
  }
  invisible(whole)
}

test_that("A chain without characters continues exactly", {
  for (engine in c("cpp", "R")) {
    run <- ExpectSameChain(
      c(7, 0, 2, 12), thin = 3, burnin = 40, engine = engine,
      resTree, DCETModel(nBin = 11, zRange = c(-2, 2), start = "origin"),
      oraclePar, TempoPriors()[c("lambda", "mu", "theta", "s")],
      moves = c(resMoves, originAge = 1),
      agePriors = list(origin = function(a) stats::dexp(a, 0.1, log = TRUE))
    )
    expect_identical(nrow(run$samples), 7L)
    expect_gt(run$acceptance[["originAge"]], 0)
  }
})

test_that("Chains with characters continue exactly", {
  chars <- MkCharacters(oracleChars, nRateCat = 2)
  model <- DCETModel(nBin = 11, zRange = c(-2, 2), start = "origin")
  LogPrior <- function(par) {
    stats::dlnorm(par$rate, log(0.3), 0.5, log = TRUE) -
      log(par$lambda) - (log(par$lambda / par$mu) - 1)^2
  }
  for (nChain in c(1, 3)) {
    run <- ExpectSameChain(
      c(10, 13, 17), thin = 2, burnin = 120, resTree, model,
      c(oraclePar, alpha = 1), c("lambda", "mu", "rate"), logPrior = LogPrior,
      characters = chars, moves = resMoves, minAcceptance = 0.9,
      charPriors = list(alpha = function(a) stats::dexp(a, log = TRUE)),
      charPower = 0.7, nChain = nChain, deltaHeat = 0.5, swapInterval = 3
    )
    # A move was dropped at burn-in, and tree moves changed the tree
    expect_false("tree" %in% names(run$moves))
    expect_gt(length(unique(lapply(run$records, `[[`, 2))), 1)
  }
})

test_that("A chain continues on the frozen model it stopped with", {
  # After a tree move the model is that of the old ages, and with parameters
  # fixed nothing rebuilds it
  ExpectSameChain(
    c(20, 20), thin = 1, burnin = 0, resTree,
    DCETModel(nBin = 11, zRange = c(-2, 2), start = "origin"), oraclePar,
    TempoPriors()["lambda"], updateParameters = FALSE,
    moves = c(node = 2, tip = 2, branch = 2, nodeAge = 3, slide = 2)
  )
})

test_that("A run may stop at the end of its burn-in", {
  whole <- ExpectSameChain(
    c(0, 5), thin = 1, burnin = 20, oracleTree, DCETModel(nBin = 11, zRange = c(-2, 2)),
    oraclePar, TempoPriors()[c("lambda", "mu")]
  )
  expect_identical(nrow(whole$samples), 5L)
})

test_that("A resumed chain keeps its settings", {
  set.seed(1)
  run <- TempoMCMC(oracleTree, DCETModel(nBin = 11, zRange = c(-2, 2)), oraclePar,
                   TempoPriors()["lambda"], nIter = 1, nSlice = 4)
  expect_error(TempoMCMC(resume = run, nIter = 1), "must be the `checkpoint`")
  expect_error(
    TempoMCMC(oracleTree, resume = run$checkpoint, nIter = 1, burnin = 5),
    "remove `tree`, `burnin`"
  )
  other <- run$checkpoint
  other$version <- "0.0.0.1"
  expect_warning(TempoMCMC(resume = other, nIter = 1), "another version")
})

test_that("Iterations are whole numbers", {
  Run <- function(nIter = 4, burnin = 0, thin = 1) {
    set.seed(1)
    TempoMCMC(oracleTree, DCETModel(nBin = 11, zRange = c(-2, 2)), oraclePar,
              TempoPriors()["lambda"], nIter, burnin, thin, nSlice = 4)
  }
  expect_error(Run(nIter = 10 / 3), "non-negative whole")
  expect_error(Run(burnin = -1), "non-negative whole")
  expect_error(Run(thin = 0.5), "positive whole")
  # Not whole only by rounding error
  expect_identical(Run(nIter = 0.07 * 100, burnin = 50 * 0.14)$samples,
                   Run(nIter = 7, burnin = 7)$samples)
  # `thin` persists unless given
  run <- Run(thin = 2)
  expect_identical(nrow(TempoMCMC(resume = run$checkpoint, nIter = 4)$samples), 2L)
  expect_identical(
    nrow(TempoMCMC(resume = run$checkpoint, nIter = 4, thin = 1)$samples), 4L
  )
  # Samples are numbered on whatever `thin` was
  Number <- function(state, i) i
  fine <- TempoMCMC(resume = Run()$checkpoint, nIter = 4, record = Number)
  coarse <- TempoMCMC(resume = fine$checkpoint, nIter = 4, thin = 2, record = Number)
  expect_equal(unlist(c(fine$records, coarse$records)), 5:10)
})
