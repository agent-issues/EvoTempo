# Unit tests of the persistent MkCharacters partition-set handle
# (`.MkCharsSetCpp`, `.MkCharsSetLogLikCpp`); the per-partition Pruner caches
# constructed in src/characters.cpp.  These do not go through TempoMCMC(),
# so they exercise the handle's state machine directly.  See R131-9 for the
# finder review's enumeration of what was not covered.

# Minimal fixture: a 5-tip phylo with a sampled ancestor, as elsewhere
csPhylo <- structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                    c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4),
  class = "phylo")
csTree <- TempoTree(csPhylo)
set.seed(131)
# Mixed partitions: binary unordered, ternary unordered, ternary ordered, and a
# Mkv-eligible binary set
csChars <- cbind(
  matrix(sample(0:1, 5 * 4, replace = TRUE), 5),
  matrix(sample(0:2, 5 * 3, replace = TRUE), 5),
  matrix(sample(0:2, 5 * 3, replace = TRUE), 5)
)
csMkAll <- MkCharacters(csChars, nState = c(rep(2, 4), rep(3, 6)),
                        ordered = c(rep(FALSE, 7), rep(TRUE, 3)))
csMkVar <- MkCharacters(csChars, nState = c(rep(2, 4), rep(3, 6)),
                        ordered = c(rep(FALSE, 7), rep(TRUE, 3)),
                        coding = "variable")
# Some perturbed branch lengths
set.seed(132)
csLen  <- stats::rexp(csTree$nTip + csTree$nNode, 3)
csLen2 <- stats::rexp(csTree$nTip + csTree$nNode, 3)

# Convenience: full fresh value from .MkCharactersCpp
Fresh <- function(tree, mk, lengths, rates = 1, variable = FALSE) {
  .MkCharactersCpp(tree, mk[["partitions"]], as.double(lengths),
                   as.double(rates), variable)
}

test_that("Handle construction and single evaluation match a fresh call", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  expect_type(handle, "externalptr")
  out <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]],
                              as.double(csLen), 1, FALSE)
  expect_equal(out, Fresh(csTree, csMkAll, csLen), tolerance = 1e-10)
})

test_that("Rate-only change (alpha move) matches a fresh call", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  # Initial build and score
  v0 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                              1, FALSE)
  # Rate-only change (same tree): CharsSetRates path.  `rates` can be a Gamma
  # grid, but here we use a single scalar
  v1 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                              1.3, FALSE)
  expect_equal(v1, Fresh(csTree, csMkAll, csLen, rates = 1.3), tolerance = 1e-10)
  # Going back to the first rate (pruner CLs stale: re-score without checkpoint)
  v2 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                              1, FALSE)
  expect_equal(v2, v0, tolerance = 1e-12)
})

test_that("Alpha-only Gamma-rates sequence matches fresh calls", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  for (alpha in c(0.3, 1, 3)) {
    rates <- GammaRates(alpha, 4)
    out <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                                as.double(rates), FALSE)
    expect_equal(out, Fresh(csTree, csMkAll, csLen, rates = rates),
                 tolerance = 1e-10)
  }
})

test_that("Tree-only change, with rates held constant, matches fresh calls", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  # Build
  .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen), 1, FALSE)
  # Propose + accept + propose + reject sequence (the state machine's open
  # checkpoint has to track which proposal the caller settled on)
  csLen3 <- csLen
  csLen3[1] <- csLen3[1] + 0.2
  v1 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen3),
                              1, FALSE)
  expect_equal(v1, Fresh(csTree, csMkAll, csLen3), tolerance = 1e-10)
  # Accept csLen3 by moving further from it
  csLen4 <- csLen3
  csLen4[2] <- csLen4[2] + 0.1
  v2 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen4),
                              1, FALSE)
  expect_equal(v2, Fresh(csTree, csMkAll, csLen4), tolerance = 1e-10)
  # Reject csLen4: next call returns to csLen3
  v3 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen3),
                              1, FALSE)
  expect_equal(v3, v1, tolerance = 1e-12)
})

test_that("Identical re-proposal returns the same value (x == s.last fast path)", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  v0 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen), 1,
                              FALSE)
  v1 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen), 1,
                              FALSE)
  expect_identical(v0, v1)
  # ... and after opening a checkpoint with csLen2, then re-asking for csLen2
  .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen2), 1, FALSE)
  v2a <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen2), 1,
                              FALSE)
  expect_equal(v2a, Fresh(csTree, csMkAll, csLen2), tolerance = 1e-10)
})

test_that("Tie-NDiff sequences stay correct (R131-3)", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  # Score baseline csLen
  .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen), 1, FALSE)
  # Propose a change at branch i (open checkpoint)
  p1 <- csLen; p1[1] <- p1[1] + 0.1
  .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(p1), 1, FALSE)
  # Second proposal at branch j (same NDiff=1 against prev AND against last:
  # tie branch).  The state machine guesses one way; whichever it guesses,
  # the returned likelihood has to be exact
  p2 <- csLen; p2[2] <- p2[2] + 0.1
  v2 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(p2), 1, FALSE)
  expect_equal(v2, Fresh(csTree, csMkAll, p2), tolerance = 1e-10)
  # And a third, equal NDiff again
  p3 <- csLen; p3[3] <- p3[3] + 0.1
  v3 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(p3), 1, FALSE)
  expect_equal(v3, Fresh(csTree, csMkAll, p3), tolerance = 1e-10)
})

test_that("Mkv (variable coding) flag can switch between calls", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkVar[["partitions"]])
  v0 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                              1, FALSE)
  v1 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                              1, TRUE)
  expect_equal(v0, Fresh(csTree, csMkVar, csLen, variable = FALSE),
               tolerance = 1e-10)
  expect_equal(v1, Fresh(csTree, csMkVar, csLen, variable = TRUE),
               tolerance = 1e-10)
  # Toggle back
  v2 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                              1, FALSE)
  expect_identical(v2, v0)
})

test_that("Handle is returned NULL after serialize/restore and the R caller rebuilds", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  copy <- unserialize(serialize(handle, NULL))
  expect_null(.MkCharsSetLogLikCpp(copy, csTree[["parent"]], as.double(csLen),
                                   1, FALSE))
  # A non-handle input is also NULL, not an error
  expect_null(.MkCharsSetLogLikCpp(NULL, csTree[["parent"]], as.double(csLen),
                                   1, FALSE))
  expect_null(.MkCharsSetLogLikCpp(list(), csTree[["parent"]], as.double(csLen),
                                   1, FALSE))
  # A fresh handle works
  handle2 <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  v <- .MkCharsSetLogLikCpp(handle2, csTree[["parent"]], as.double(csLen),
                            1, FALSE)
  expect_equal(v, Fresh(csTree, csMkAll, csLen), tolerance = 1e-10)
})

test_that(".MkCacheCpp(clear=TRUE) bumps the generation and the handle resets", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  v0 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                              1, FALSE)
  .MkCacheCpp(TRUE, FALSE)  # clears registry AND bumps charsGeneration
  # The handle is still valid; its generation stamp no longer matches, so the
  # next call takes the CharsReset path internally and rebuilds the pruners
  v1 <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                              1, FALSE)
  expect_equal(v1, v0, tolerance = 1e-12)
})

test_that("Input validation and recovery after a failed evaluation", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  expect_error(.MkCharsSetCpp(1L, csMkAll[["partitions"]]), "two tips")
  expect_error(.MkCharsSetLogLikCpp(handle, csTree[["parent"]],
                                    as.double(csLen), numeric(0), FALSE),
               "`rates` is empty")
  # A tree the pruner rejects should leave the handle in a reset, rebuildable
  # state (next call reconstructs and scores correctly).
  badParent <- csTree[["parent"]]
  badParent[1] <- 2L  # tip pointed as a parent
  expect_error(.MkCharsSetLogLikCpp(handle, badParent, as.double(csLen),
                                    1, FALSE))
  v <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                            1, FALSE)
  expect_equal(v, Fresh(csTree, csMkAll, csLen), tolerance = 1e-10)
})

test_that("Many-step random proposal sequence stays within 1e-10 of a fresh call", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  set.seed(134)
  cur <- csLen
  rate <- 1
  for (i in seq_len(80)) {
    kind <- sample(c("len", "rate", "both"), 1, prob = c(5, 1, 1))
    if (kind %in% c("len", "both")) {
      cur[sample.int(length(cur), 1)] <- stats::rexp(1, 3)
    }
    if (kind %in% c("rate", "both")) {
      rate <- rate * exp(stats::runif(1, -0.3, 0.3))
    }
    v <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(cur),
                              rate, FALSE)
    expect_equal(v, Fresh(csTree, csMkAll, cur, rates = rate), tolerance = 1e-10)
  }
})

test_that("EVOTEMPO_MK_CACHE_CHECK=1 cross-check passes across proposals", {
  # Exercises CharsFreshLogLik() and the self-check branch of
  # MkCharsSetLogLikCpp (R131-9 Signal B).
  withr::local_envvar(EVOTEMPO_MK_CACHE_CHECK = "1")
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  set.seed(235)
  cur <- csLen
  rate <- 1
  for (i in seq_len(30)) {
    cur[sample.int(length(cur), 1)] <- stats::rexp(1, 3)
    if (i %% 5 == 0) rate <- rate * exp(stats::runif(1, -0.2, 0.2))
    v <- .MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(cur),
                              rate, FALSE)
    expect_equal(v, Fresh(csTree, csMkAll, cur, rates = rate),
                 tolerance = 1e-10)
  }
  # Same under variable = TRUE
  handleV <- .MkCharsSetCpp(csTree[["nTip"]], csMkVar[["partitions"]])
  for (i in seq_len(15)) {
    cur[sample.int(length(cur), 1)] <- stats::rexp(1, 3)
    v <- .MkCharsSetLogLikCpp(handleV, csTree[["parent"]], as.double(cur),
                              1, TRUE)
    expect_equal(v, Fresh(csTree, csMkVar, cur, variable = TRUE),
                 tolerance = 1e-10)
  }
})

test_that("A dead handle (e.g. after a checkpoint reload) is rebuilt", {
  handle <- .MkCharsSetCpp(csTree[["nTip"]], csMkAll[["partitions"]])
  dead <- unserialize(serialize(handle, NULL))
  expect_null(.MkCharsSetLogLikCpp(dead, csTree[["parent"]], as.double(csLen),
                                   1, FALSE))
  ce <- new.env(parent = emptyenv())
  ce[["ptr"]] <- dead
  oldEnv <- .mkCharsCache[["env"]]
  .mkCharsCache[["env"]] <- ce
  withr::defer(.mkCharsCache[["env"]] <- oldEnv)
  v <- withr::with_options(
    list(EvoTempo.engine = "cpp", EvoTempo.mkCharCache = TRUE),
    .MkCharactersLogLik(csTree, csMkAll, csLen, NULL))
  expect_equal(v, Fresh(csTree, csMkAll, csLen), tolerance = 1e-10)
  expect_false(identical(ce[["ptr"]], dead))
  expect_equal(.MkCharsSetLogLikCpp(ce[["ptr"]], csTree[["parent"]],
                                    as.double(csLen), 1, FALSE), v)
})

test_that("Partition errors are raised as R errors and leave no handle", {
  parts <- csMkAll[["partitions"]]
  bad <- parts
  bad[[1]][["nCol"]] <- bad[[1]][["nCol"]] + 1L
  expect_error(.MkCharsSetCpp(csTree[["nTip"]], bad), "do not match the tree")
  empty <- parts
  empty[[1]][["nCol"]] <- 0L
  empty[[1]][["tip"]] <- numeric(0)
  empty[[1]][["count"]] <- integer(0)
  handle <- .MkCharsSetCpp(csTree[["nTip"]], empty)
  expect_error(.MkCharsSetLogLikCpp(handle, csTree[["parent"]], as.double(csLen),
                                    1, FALSE), "at least|>= 1 character")
})
