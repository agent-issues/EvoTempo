# Round-3 Item 0c: pin the TempoMCMC() internal caches against fresh
# recomputation at every iteration, under a random walk of accepted moves of
# every type.  Controlled by Sys.setenv(EVOTEMPO_CACHE_CHECK = "1").

skip_if_not_check <- function() {
  if (!identical(Sys.getenv("EVOTEMPO_CACHE_CHECK"), "1")) {
    testthat::skip("Set EVOTEMPO_CACHE_CHECK=1 to run cache-pinning tests (slow).")
  }
}

test_that("st$augLL matches .LogAugmented across every move type", {
  skip_if_not_check()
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
})
