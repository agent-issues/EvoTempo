# Round-3 Item 0c: pin the TempoMCMC() internal caches against fresh
# recomputation at every iteration, under a random walk of accepted moves of
# every type.  The check is switched on for the duration of each test by
# setting EVOTEMPO_CACHE_CHECK = "1"; TempoMCMC() then stop()s if a cached
# value differs from its recomputation.

CacheCheckOn <- function(envir = parent.frame()) {
  old <- Sys.getenv("EVOTEMPO_CACHE_CHECK", unset = NA)
  Sys.setenv(EVOTEMPO_CACHE_CHECK = "1")
  restore <- if (is.na(old)) {
    quote(Sys.unsetenv("EVOTEMPO_CACHE_CHECK"))
  } else {
    bquote(Sys.setenv(EVOTEMPO_CACHE_CHECK = .(old)))
  }
  do.call("on.exit", list(restore, add = TRUE), envir = envir)
}

test_that("st$augLL matches .LogAugmented across every move type", {
  CacheCheckOn()
  expect_true(.CacheCheckOn())
  tree <- structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
                         edge.length = c(1, 2, 2, 3),
                         tip.label = c("a", "b", "c"), Nnode = 2),
                    class = "phylo")
  model <- DCETModel(nBin = 11, zRange = c(-2, 2), beta = 1, gamma = 1)
  priors <- TempoPriors()
  chars <- matrix(c(0L, 1L, 0L, 1L, 0L, 0L), 3)
  set.seed(1)
  run <- TempoMCMC(tree, model, start = list(lambda = 0.5, mu = 0.2, psi = 0.1,
                                             theta = 0.1, s = 1, rate = 0.5),
                   priors, nIter = 30L, burnin = 0L, thin = 1L,
                   nSlice = 5L, characters = chars,
                   moves = c(tree = 1, node = 2, tip = 2, branch = 2, joint = 1,
                             shift = 1, nodeAge = 2, slide = 1),
                   minAcceptance = 0)
  # The pinning is done inside TempoMCMC() — this run just has to complete
  # under EVOTEMPO_CACHE_CHECK = "1" without stop().
  expect_true(is.data.frame(run$samples))
  expect_identical(Sys.getenv("EVOTEMPO_CACHE_CHECK"), "1")
})

test_that("Cache survives fnpr, saJump, originAge, SA tips, Gamma rates and updateParameters=FALSE", {
  # R130-3: the shipped test exercises a narrow slice of moves.  Here we
  # exercise every move the empirical pipelines schedule, including moves on
  # sampled-ancestor ages, fnpr, saJump, originAge; a free origin; and a
  # chain under Gamma alpha with charPriors.  Each run must complete with
  # EVOTEMPO_CACHE_CHECK = "1" without a .CacheCheck() stop().
  CacheCheckOn()
  expect_true(.CacheCheckOn())
  # 5-tip phylo with a sampled ancestor (branch 3 length 0)
  phy <- structure(
    list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                      c(9, 4), c(9, 5)),
         edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
         tip.label = c("a", "b", "f", "c", "d"), Nnode = 4, root.edge = 0.6),
    class = "phylo")
  tree <- TempoTree(phy, ranges = cbind(c(0.2, 0, 0.5, 0.5, 0),
                                        c(2.5, 0, 3, 3.5, 0)))
  model <- DCETModel(nBin = 11, zRange = c(-2, 2), beta = 1, gamma = 1)
  mFree <- DCETModel(nBin = 11, zRange = c(-2, 2), beta = 1, gamma = 1,
                     start = "origin")
  priors <- TempoPriors()
  chars <- matrix(sample(c(0L, 1L, 2L, NA_integer_), 5 * 6, replace = TRUE), 5)
  mkV <- MkCharacters(chars, nState = 3, coding = "variable", nRateCat = 4)
  cPrior <- list(alpha = function(a) stats::dexp(a, 1, log = TRUE))
  start <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.1, s = 1,
                rate = 0.5)
  startA <- c(start, alpha = 0.8)
  # (1) Full move menu with Gamma rates and alpha
  set.seed(101)
  expect_true(is.data.frame(TempoMCMC(
    tree, model, startA, priors, nIter = 30L, burnin = 0L, thin = 1L,
    nSlice = 5L, characters = mkV, charPriors = cPrior,
    moves = c(tree = 1, node = 1, tip = 1, branch = 1, joint = 1, shift = 1,
              nodeAge = 2, fossilAge = 2, slide = 1, saJump = 2, fnpr = 2),
    minAcceptance = 0)$samples))
  # (2) The two moves that go through .AgeMove() (V130-1): originAge with a
  # free origin, rootAge with a free root.  Each must be accepted at least
  # once for the check to have seen the acceptance branch.
  set.seed(102)
  runOrigin <- TempoMCMC(
    tree, mFree, start, priors, nIter = 60L, burnin = 0L, thin = 1L,
    nSlice = 5L, characters = chars, nState = 3L,
    moves = c(branch = 1, nodeAge = 2, originAge = 3, slide = 1),
    agePriors = list(origin = function(a) -a),
    minAcceptance = 0)
  expect_true(is.data.frame(runOrigin$samples))
  expect_gt(runOrigin$acceptance[["originAge"]], 0)
  mRoot <- DCETModel(nBin = 11, zRange = c(-2, 2), beta = 1, gamma = 1,
                     start = "root")
  set.seed(104)
  runRoot <- TempoMCMC(
    tree, mRoot, start, priors, nIter = 60L, burnin = 0L, thin = 1L,
    nSlice = 5L, characters = chars, nState = 3L,
    moves = c(branch = 1, nodeAge = 2, rootAge = 3, slide = 1),
    agePriors = list(root = function(a) -a),
    minAcceptance = 0)
  expect_true(is.data.frame(runRoot$samples))
  expect_gt(runRoot$acceptance[["rootAge"]], 0)
  # (3) updateParameters = FALSE path of .ShiftMove and companions
  set.seed(103)
  expect_true(is.data.frame(TempoMCMC(
    tree, model, start, priors, nIter = 20L, burnin = 0L, thin = 1L,
    nSlice = 5L, characters = chars, nState = 3L,
    moves = c(node = 1, tip = 1, branch = 1, shift = 1, nodeAge = 2),
    updateParameters = FALSE, minAcceptance = 0)$samples))
})
