# MkCharacters(): states per character, ordered characters, ambiguity,
# Mkv per missing-data mask and discrete Gamma rates (#47, #97).
# ((a:2,(b:1.5,f:0):1.5):1,(c:1.2,d:3.3):0.7); a, c fossils; f sampled ancestor
mkPhylo <- structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                    c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4, root.edge = 0.6),
  class = "phylo")
mkTree <- TempoTree(mkPhylo)
mkPar <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.3, s = 1, rate = 0.4)
mkModel <- DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7)
set.seed(11)
mkLengths <- runif(9, 0.05, 0.6)
mkLengths[3] <- 0  # the sampled ancestor
# Five characters: binary, ordered three-state with a set, unordered
# four-state, ordered four-state with missing cells, binary with {01}
mkCells <- matrix(c("0", "1", "1", "0", "?",
                    "0", "{01}", "2", "1", "2",
                    "3", "0", "1", "1", "2",
                    "0", "3", "-", "2", "1",
                    "1", "{01}", "0", "0", "1"), 5)
mkOrdered <- c(FALSE, TRUE, FALSE, TRUE, FALSE)

# Matrix exponential by scaling and squaring of a Taylor series
MatExp <- function(A) {
  j <- max(0, ceiling(log2(max(abs(A)) * 10)))
  A <- A / 2^j
  out <- term <- diag(nrow(A))
  for (k in 1:25) {
    term <- term %*% A / k
    out <- out + term
  }
  for (i in seq_len(j)) out <- out %*% out
  out
}

test_that(".LastGammaRates() follows its arguments", {
  for (args in list(c(0.5, 4), c(0.5, 4), c(0.7, 4), c(0.7, 6), c(0.5, 4))) {
    expect_identical(.LastGammaRates(args[[1]], args[[2]]),
                     GammaRates(args[[1]], args[[2]]))
  }
  # A failed call leaves nothing behind
  for (i in 1:2) expect_error(.LastGammaRates(0, 4), "positive")
  expect_identical(.LastGammaRates(0.5, 4), GammaRates(0.5, 4))
})

test_that("GammaRates() matches fnDiscretizeGamma", {
  # Yang (1994), Table 1: alpha = 0.5, four categories
  expect_equal(GammaRates(0.5), c(0.0334, 0.2519, 0.8203, 2.8944), tolerance = 2e-3)
  for (a in c(0.1, 1.1, 20)) {
    expect_equal(mean(GammaRates(a, 6)), 1, tolerance = 1e-12)
    expect_true(all(diff(GammaRates(a, 6)) > 0))
  }
  expect_equal(GammaRates(3, 1), 1)
  expect_error(GammaRates(0), "positive")
  expect_error(GammaRates(c(1, 2)), "positive")
  for (bad in list(2.5, 0, -1, NA, c(2, 4), "4")) {
    expect_error(GammaRates(1, bad), "`nCat`")
  }
})

test_that("MkCharacters() reads states, sets and unknowns", {
  num <- matrix(c(0, 1, NA, 2, 1, 0, 1, 1, 0, 0), 5)
  mk <- MkCharacters(num)
  expect_s3_class(mk, "MkCharacters")
  expect_equal(mk$nState, c(3L, 2L))
  expect_equal(mk$nChar, 2L)
  expect_equal(.NCharacters(mk), 2L)
  expect_equal(.NCharacters(num), 2L)
  chr <- MkCharacters(matrix(c("0", "1", "?", "2", "1", "0", "1", "1", "0", "0"), 5))
  expect_equal(chr$partitions, mk$partitions)
  # An NA cell is unknown, and a character may be unknown at every tip
  chrNA <- MkCharacters(matrix(c("0", "1", NA, "2", "1", "0", "1", "1", "0", "0"), 5))
  expect_equal(chrNA$partitions, mk$partitions)
  empty <- MkCharacters(cbind(num[, 2], NA))
  expect_equal(empty$nState, c(2L, 2L))
  for (engine in c("cpp", "R")) {
    expect_equal(MkLikelihood(mkTree, empty, mkLengths, engine = engine),
                 MkLikelihood(mkTree, num[, 2, drop = FALSE], mkLengths, engine = engine),
                 tolerance = 1e-12)
  }
  # A full set is unknown; a partial set sums over its states
  full <- MkCharacters(matrix(c("0", "1", "{01}", "0", "1"), 5))
  gap <- MkCharacters(matrix(c("0", "1", "?", "0", "1"), 5))
  expect_equal(full$partitions, gap$partitions)
  part <- MkCharacters(matrix(c("0", "1", "(01)", "0", "2"), 5))
  expect_equal(array(part$partitions[[1]]$tip, c(3, 1, 5))[, 1, 3], c(1, 1, 0))
  # A two-state ordered character is unordered; a default K for an ordered
  # character is announced
  expect_message(ordK <- MkCharacters(num, ordered = TRUE), "nState")
  expect_false(ordK$ordered[[2]])
  expect_true(ordK$ordered[[1]])
  expect_silent(MkCharacters(num, nState = c(3, 2), ordered = TRUE))
  # "/" sets and states of several digits
  slash <- MkCharacters(matrix(c("0/1", "12", "3", "?", "1/12"), 5), nState = 13)
  expect_equal(slash$nState, 13L)
  tip <- array(slash$partitions[[1]]$tip, c(13, 1, 5))
  expect_equal(which(tip[, 1, 1] == 1), 1:2)
  expect_equal(which(tip[, 1, 2] == 1), 13)
  expect_equal(which(tip[, 1, 5] == 1), c(2, 13))
  expect_error(MkCharacters(matrix(c("0/", "1", "2"), 3)), "Cannot read")
  expect_error(MkCharacters(matrix(c("0", "x", "1"), 3)), "Cannot read")
  expect_error(MkCharacters(matrix(c(0, -1, 1), 3)), "whole numbers")
  expect_error(MkCharacters(matrix(0:1, 1)), "two rows")
  expect_error(MkCharacters(num, nState = 2), "exceed")
  expect_error(MkCharacters(num, nState = c(3, 2, 2)), "one per character")
  expect_error(MkCharacters(num, nState = 1.5), "whole number")
  expect_error(MkCharacters(num, ordered = NA), "TRUE or FALSE")
  expect_error(MkCharacters(num, nRateCat = 0), "nRateCat")
  expect_error(MkCharacters(num, nRateCat = 2.5), "nRateCat")
  expect_error(MkCharacters(num, coding = "informative"))
  # Not variable: every scored cell holds the same state (or set)
  expect_error(MkCharacters(matrix(c(1, 1, NA, 1, 1, 0, 1, 1, 0, 0), 5),
                            coding = "variable"), "Character\\(s\\) 1 cannot")
  expect_error(MkCharacters(matrix(c("{01}", "{01}", "?", "{01}", "{01}"), 5, 1)[, c(1, 1)],
                            nState = 3, coding = "variable"), "1, 2 cannot")
  # Consistent with a constant character only through a set: kept, as RevBayes
  expect_s3_class(MkCharacters(matrix(c("{01}", "0", "?", "0", "0"), 5), nState = 3,
                               coding = "variable"), "MkCharacters")
})

test_that("Plain Mk on MkCharacters equals MkLikelihood() on a matrix", {
  set.seed(3)
  chars <- matrix(sample(0:2, 5 * 6, replace = TRUE), 5)
  chars[2, 3] <- NA
  mk <- MkCharacters(chars, nState = 3)
  for (engine in c("cpp", "R")) {
    expect_equal(MkLikelihood(mkTree, mk, mkLengths, engine = engine),
                 MkLikelihood(mkTree, chars, mkLengths, 3, engine = "R"),
                 tolerance = 1e-12)
  }
  # nRateCat = 1 ignores alpha
  expect_equal(MkLikelihood(mkTree, mk, mkLengths, alpha = 3),
               MkLikelihood(mkTree, mk, mkLengths))
})

test_that("Ordered characters and sets follow the rate matrix", {
  cherry <- structure(list(edge = rbind(c(3, 1), c(3, 2)), edge.length = c(1, 1),
                           tip.label = c("a", "b"), Nnode = 1), class = "phylo")
  lengths <- c(0.3, 0.5, 0)
  for (K in 3:5) {
    Q <- .MkRateMatrix(K, TRUE)
    expect_equal(-sum(diag(Q)) / K, 1)
    expect_true(all(Q[abs(row(Q) - col(Q)) > 1] == 0))
    P <- MatExp(Q * 0.8)
    states <- matrix(c(0, K - 1, 1, 1, 0, 2), 2)
    mk <- MkCharacters(states, nState = K, ordered = TRUE)
    expected <- sum(log(P[cbind(states[1, ] + 1, states[2, ] + 1)] / K))
    for (engine in c("cpp", "R")) {
      expect_equal(MkLikelihood(cherry, mk, lengths, engine = engine), expected,
                   tolerance = 1e-10)
    }
    # A set sums over its states
    set <- MkCharacters(matrix(c("0", "{12}"), 2), nState = K, ordered = TRUE)
    expect_equal(MkLikelihood(cherry, set, lengths),
                 log(sum(P[1, 2:3]) / K), tolerance = 1e-10)
  }
})

test_that("MkCharacters likelihoods agree between engines", {
  for (coding in c("all", "variable")) {
    for (nCat in c(1, 4)) {
      mk <- MkCharacters(mkCells, ordered = mkOrdered, coding = coding,
                         nRateCat = nCat)
      for (alpha in c(0.2, 1.1, 8)) {
        cpp <- MkLikelihood(mkTree, mk, mkLengths, alpha = alpha, engine = "cpp")
        ref <- MkLikelihood(mkTree, mk, mkLengths, alpha = alpha, engine = "R")
        expect_true(is.finite(cpp))
        expect_equal(cpp, ref, tolerance = 1e-10)
      }
    }
  }
  mk <- MkCharacters(mkCells, nRateCat = 4)
  expect_error(MkLikelihood(mkTree, mk, mkLengths), "`alpha` is needed")
  expect_error(MkLikelihood(TempoTree(structure(
    list(edge = rbind(c(3, 1), c(3, 2)), edge.length = c(1, 1),
         tip.label = c("a", "b"), Nnode = 1), class = "phylo")),
    mk, c(1, 1, 0), alpha = 1), "one row per tip")
})

test_that("The Mkv correction conditions on variability per mask", {
  # Every variable pattern of a mask: conditional probabilities sum to 1
  Patterns <- function(K, nScored) {
    grid <- as.matrix(expand.grid(rep(list(seq_len(K) - 1L), nScored)))
    grid[apply(grid, 1, function(x) length(unique(x)) > 1), , drop = FALSE]
  }
  cases <- list(list(K = 2, ordered = FALSE, missing = integer(0), nCat = 4),
                list(K = 2, ordered = FALSE, missing = 3L, nCat = 1),
                list(K = 3, ordered = TRUE, missing = 5L, nCat = 4),
                list(K = 3, ordered = FALSE, missing = integer(0), nCat = 3))
  for (case in cases) {
    scored <- setdiff(1:5, case$missing)
    pats <- Patterns(case$K, length(scored))
    total <- 0
    for (i in seq_len(nrow(pats))) {
      x <- rep(NA_integer_, 5)
      x[scored] <- pats[i, ]
      mk <- MkCharacters(matrix(x, 5), nState = case$K, ordered = case$ordered,
                         coding = "variable", nRateCat = case$nCat)
      total <- total + exp(MkLikelihood(mkTree, mk, mkLengths, alpha = 0.6,
                                        engine = "R"))
    }
    expect_equal(total, 1, tolerance = 1e-12)
  }
  # RevBayes's mixture correction: log mean_c L_c - log(1 - mean_c P_c)
  x <- matrix(c(0, 1, NA, 1, 2), 5)
  rates <- GammaRates(0.6, 4)
  L <- vapply(rates, function(r) {
    exp(MkLikelihood(mkTree, MkCharacters(x, nState = 3), mkLengths * r))
  }, 0)
  P <- vapply(rates, function(r) {
    3 * exp(MkLikelihood(mkTree, MkCharacters(matrix(c(0, 0, NA, 0, 0), 5), nState = 3),
                         mkLengths * r))
  }, 0)
  mk <- MkCharacters(x, nState = 3, coding = "variable", nRateCat = 4)
  for (engine in c("cpp", "R")) {
    expect_equal(MkLikelihood(mkTree, mk, mkLengths, alpha = 0.6, engine = engine),
                 log(mean(L)) - log1p(-mean(P)), tolerance = 1e-12)
  }
  # Characters with one mask share one correction
  two <- MkCharacters(cbind(x, c(1, 0, NA, 1, 1)), nState = 3, coding = "variable")
  expect_equal(two$partitions[[1]]$count, 2L)
  expect_equal(two$partitions[[1]]$nCol, 3L)
})

test_that("TempoMCMC() samples the Gamma shape, identically in both engines", {
  mk <- MkCharacters(mkCells, ordered = mkOrdered, coding = "variable", nRateCat = 4)
  priors <- c(TempoPriors()["theta"],
              rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
  aPrior <- list(alpha = function(a) stats::dexp(a, 1, log = TRUE))
  start <- c(mkPar, alpha = 0.8)
  Run <- function(engine, charPriors = aPrior, ...) {
    set.seed(5)
    TempoMCMC(mkTree, mkModel, start, priors, nIter = 6, burnin = 20, nSlice = 4,
              characters = mk, charPriors = charPriors,
              moves = c(node = 1, tip = 1, branch = 1, shift = 1, nodeAge = 1),
              minAcceptance = 0, engine = engine, ...)
  }
  cpp <- Run("cpp")
  ref <- Run("R")
  expect_equal(cpp$samples, ref$samples, tolerance = 1e-7)
  expect_equal(cpp$acceptance, ref$acceptance)
  expect_equal(names(cpp$samples)[1:4], c("theta", "rate", "alpha", "logPost"))
  expect_true("alpha" %in% names(cpp$acceptance))
  expect_gt(length(unique(cpp$samples$alpha)), 1)
  # logPost includes the character likelihood and the prior of alpha
  st <- cpp$state
  lengths <- .CharacterLengths(st$tree, st$set$grid$x, st$paths, st$par$rate,
                               mkModel$gamma)
  expect_equal(
    cpp$samples$logPost[[6]],
    .LogAugmented(st$tree, st$set, st$paths, st$bin) +
      MkLikelihood(st$tree, mk, lengths, alpha = st$par$alpha) +
      .LogPrior(st$par, priors) + aPrior$alpha(st$par$alpha),
    tolerance = 1e-10)
  expect_equal(st$charLL, MkLikelihood(st$tree, mk, lengths, alpha = st$par$alpha))
  # `charLL` is the last column, and moves with the chain (#48)
  expect_equal(names(cpp$samples)[[ncol(cpp$samples)]], "charLL")
  expect_equal(cpp$samples$charLL[[6]], st$charLL)
  expect_gt(length(unique(cpp$samples$charLL)), 1)
  # Fixed alpha: no move, the start value throughout
  fixed <- Run("cpp", charPriors = list())
  expect_equal(fixed$samples$alpha, rep(0.8, 6))
  expect_false("alpha" %in% names(fixed$acceptance))
  held <- Run("cpp", updateParameters = FALSE)
  expect_equal(held$samples$alpha, rep(0.8, 6))
  # Without rate categories, MkCharacters gives the matrix chain
  chars <- matrix(as.integer(mkCells[, c(1, 3)] == "1"), 5)
  chars[is.na(suppressWarnings(as.integer(mkCells[, c(1, 3)])))] <- NA
  RunPlain <- function(characters) {
    set.seed(8)
    TempoMCMC(mkTree, mkModel, mkPar, priors, nIter = 5, nSlice = 4,
              characters = characters,
              moves = c(node = 1, tip = 1, branch = 1, shift = 1), minAcceptance = 0)
  }
  expect_equal(RunPlain(MkCharacters(chars, nState = 2))$samples,
               RunPlain(chars)$samples, tolerance = 1e-10)
  expect_equal(TempoMoves(mkTree, mk, mkModel), TempoMoves(mkTree, chars, mkModel))
})

test_that("TempoMCMC() checks the Gamma shape and its prior", {
  mk <- MkCharacters(mkCells, nRateCat = 4)
  priors <- TempoPriors()["theta"]
  Run <- function(start = c(mkPar, alpha = 1), charPriors = list(),
                  characters = mk, pri = priors) {
    TempoMCMC(mkTree, mkModel, start, pri, nIter = 1, nSlice = 4,
              characters = characters, charPriors = charPriors,
              moves = c(node = 1), minAcceptance = 0)
  }
  expect_error(Run(start = mkPar), "start\\$alpha")
  expect_error(Run(start = c(mkPar, alpha = -1)), "start\\$alpha")
  expect_error(Run(charPriors = list(beta = function(a) 0)), "charPriors")
  expect_error(Run(charPriors = list(function(a) 0)), "charPriors")
  expect_error(Run(pri = c(priors, alpha = function(a) 0)), "goes in `charPriors`")
  expect_error(Run(charPriors = list(alpha = function(a) -Inf)), "outside the support")
  expect_error(Run(charPriors = list(alpha = 5)), "must be a function")
  expect_error(Run(charPriors = list(alpha = "dexp")), "must be a function")
  expect_equal(nrow(Run(charPriors = NULL)$samples), 1)
  expect_error(Run(characters = MkCharacters(mkCells),
                   charPriors = list(alpha = function(a) 0)), "nRateCat")
  expect_equal(nrow(Run()$samples), 1)
  # A proposal outside the prior's support is rejected
  set <- .AddSlices(mkTree, .Precompute(mkTree, mkPar, mkModel), 4)
  st <- list(tree = mkTree, par = c(mkPar, alpha = 1), set = set, charLL = 0)
  res <- .AlphaMove(st, 1, function(a) if (a == 1) 0 else -Inf,
                    function(...) stop("not called"))
  expect_false(res$accepted)
  expect_identical(res$state, st)
})

# Independent exact reference for exp(Q t): uniformization by a direct
# Poisson sum (no halving or squaring), to a tail below 1e-20
RefTransition <- function(Q, t) {
  K <- nrow(Q)
  if (t == 0) return(diag(K))
  mu <- max(-diag(Q))
  x <- mu * t
  B <- diag(K) + Q / mu
  N <- ceiling(x + 20 * sqrt(x) + 40 + K)
  term <- diag(K)
  P <- stats::dpois(0, x) * term
  for (n in seq_len(N)) {
    term <- term %*% B
    w <- stats::dpois(n, x)
    if (w > 0) P <- P + w * term
  }
  P
}

# Exact log site likelihoods of one partition (coding "all"), by plain
# pruning with RefTransition() and per-node rescaling
RefLogLik <- function(tree, cells, K, ordered, lengths, rates = 1) {
  mk <- MkCharacters(cells, nState = K, ordered = ordered)
  g <- mk$partitions[[1]]
  Q <- .MkRateMatrix(K, ordered)
  nTip <- tree$nTip
  tip <- array(g$tip, c(K, g$nCol, nTip))
  perCat <- vapply(rates, function(r) {
    part <- vector("list", nTip + tree$nNode)
    for (i in seq_len(nTip)) part[[i]] <- matrix(tip[, , i], K)
    logScale <- numeric(g$nCol)
    for (v in tree$postorder) {
      a <- 1
      for (kid in tree$kids[v - nTip, ]) {
        a <- a * (RefTransition(Q, r * lengths[[kid]]) %*% part[[kid]])
      }
      mx <- apply(a, 2, max)
      part[[v]] <- a / rep(ifelse(mx > 0, mx, 1), each = K)
      logScale <- logScale + log(mx)
    }
    log(colSums(part[[tree$root]]) / K) + logScale
  }, numeric(g$nCol))
  perCat <- matrix(perCat, g$nCol)
  top <- apply(perCat, 1, max)
  site <- log(rowMeans(exp(perCat - top))) + top
  site[top == -Inf] <- -Inf
  structure(sum(site), site = site)
}

# A random binary tree of n tips (coalescent-like heights; tips at 0, so all
# extant), as a phylo object built without ape
RandomPhylo <- function(n, seed) {
  set.seed(seed)
  active <- seq_len(n)
  height <- numeric(2 * n - 1)
  edge <- NULL
  node <- n
  h <- 0
  while (length(active) > 1) {
    h <- h + stats::rexp(1, choose(length(active), 2))
    pick <- sample(active, 2)
    node <- node + 1
    height[node] <- h
    edge <- rbind(edge, c(node, pick[1]), c(node, pick[2]))
    active <- c(setdiff(active, pick), node)
  }
  root <- node
  # Renumber internal nodes so that the root is n + 1 (ape's convention)
  internal <- (n + 1):(2 * n - 1)
  map <- integer(2 * n - 1)
  map[c(seq_len(n), rev(internal))] <- c(seq_len(n), internal)
  e <- cbind(map[edge[, 1]], map[edge[, 2]])
  hh <- numeric(2 * n - 1)
  hh[map] <- height
  structure(list(edge = e, edge.length = hh[e[, 1]] - hh[e[, 2]],
                 tip.label = paste0("t", seq_len(n)), Nnode = n - 1L),
            class = "phylo")
}

test_that("Ordered transition probabilities are exact at small and large t (R98-13)", {
  for (K in 3:10) {
    Q <- .MkRateMatrix(K, TRUE)
    expect_identical(.MkTransition(Q, 0), diag(K))
    for (t in c(1e-300, 1e-200, 1e-12, 1e-6, 1e-3, 0.1, 1, 10, 100)) {
      P <- .MkTransition(Q, t)
      ref <- RefTransition(Q, t)
      expect_true(all(P >= 0))
      keep <- ref > 1e-290
      expect_lt(max(abs(P[keep] - ref[keep]) / ref[keep]), 1e-12)
      expect_true(all(P[!keep] <= 1e-280))
    }
  }
  # Moderate t: the Taylor reference agrees too
  Q <- .MkRateMatrix(6, TRUE)
  expect_equal(.MkTransition(Q, 0.7), MatExp(Q * 0.7), tolerance = 1e-13)
})

test_that("Ordered characters with a sampled ancestor at small rates are exact", {
  # Review of #98 (R98-13): eigendecomposition P(0) gave -Inf (C++) / NaN (R)
  x <- matrix(c(4, 4, 0, 4, 4), 5)
  for (rate in c(1e-4, 1e-3, 0.01, 0.1, 1)) {
    ref <- RefLogLik(mkTree, x, 5, TRUE, rate * mkLengths)
    mk <- MkCharacters(x, nState = 5, ordered = TRUE)
    for (engine in c("cpp", "R")) {
      value <- MkLikelihood(mkTree, mk, rate * mkLengths, engine = engine)
      expect_true(is.finite(value))
      expect_equal(value, c(ref), tolerance = 1e-10)
    }
  }
  # Unordered: closed-form JC in both engines, exact at tiny lengths
  y <- matrix(c(1, 0, 2, 2, 0), 5)
  for (rate in c(1e-10, 1e-6, 1)) {
    ref <- RefLogLik(mkTree, y, 3, FALSE, rate * mkLengths)
    mk <- MkCharacters(y, nState = 3)
    for (engine in c("cpp", "R")) {
      expect_equal(MkLikelihood(mkTree, mk, rate * mkLengths, engine = engine), c(ref),
                   tolerance = 1e-10)
    }
  }
})

test_that("Both engines match the exact reference over K, rates and alpha", {
  tree <- TempoTree(RandomPhylo(30, 9801))
  lengths <- numeric(tree$nTip + tree$nNode)
  child <- which(!is.na(tree$parent))
  lengths[child] <- tree$age[tree$parent[child]] - tree$age[child]
  lengths <- lengths / max(tree$age)
  set.seed(9802)
  for (K in c(3, 5, 7, 10)) {
    x <- matrix(sample.int(K, 30 * 3, replace = TRUE) - 1L, 30)
    x[sample(length(x), 9)] <- NA
    for (alpha in c(1e-3, 1, 1e3)) {
      mk <- MkCharacters(x, nState = K, ordered = TRUE, nRateCat = 4)
      for (rate in c(1e-6, 1e-2, 1, 10)) {
        ref <- RefLogLik(tree, x, K, TRUE, rate * lengths, GammaRates(alpha, 4))
        # The C++ engine does not rescale: a character with likelihood below
        # about 1e-300 underflows there (documented); compare it elsewhere
        underflow <- min(attr(ref, "site")) < -690
        for (engine in c("cpp", "R")) {
          value <- MkLikelihood(tree, mk, rate * lengths, alpha = alpha, engine = engine)
          if (engine == "cpp" && underflow) {
            expect_false(is.nan(value))
            next
          }
          expect_true(is.finite(value))
          expect_equal(value, c(ref), tolerance = 1e-9)
        }
      }
    }
  }
})

test_that("Non-finite character likelihoods are reported, not propagated", {
  # A constant pattern that is certain to rounding: -Inf in both engines (R98-2)
  x <- matrix(c(0, 1, 0, 0, 0, 1, 0, 0, 0, 0), 5)
  mk <- MkCharacters(x, coding = "variable", nRateCat = 4)
  for (engine in c("cpp", "R")) {
    expect_identical(MkLikelihood(mkTree, mk, 1e-20 * mkLengths, alpha = 1,
                                  engine = engine), -Inf)
  }
  # ... which TempoMCMC() refuses at the start (R98-1)
  for (engine in c("cpp", "R")) {
    expect_error(
      TempoMCMC(mkTree, mkModel, c(mkPar[names(mkPar) != "rate"], rate = 1e-20, alpha = 1),
                TempoPriors()["theta"], nIter = 1, nSlice = 4, characters = mk,
                moves = c(node = 1), minAcceptance = 0, engine = engine),
      "not finite")
  }
})

test_that("MkCharacters() keeps row names and checks them against the tree", {
  x <- matrix(c(0, 1, 1, 0, 1), 5, dimnames = list(mkTree$tipLabel, NULL))
  mk <- MkCharacters(x)
  expect_equal(mk$tipLabel, mkTree$tipLabel)
  expect_equal(MkLikelihood(mkTree, mk, mkLengths),
               MkLikelihood(mkTree, unname(x), mkLengths))
  # Default row names 1..n are kept, and scored by position (not tip labels)
  numbered <- MkCharacters(`rownames<-`(unname(x), as.character(1:5)))
  expect_identical(numbered$tipLabel, as.character(1:5))
  expect_identical(MkLikelihood(mkTree, numbered, mkLengths),
                   MkLikelihood(mkTree, mk, mkLengths))
})

test_that("Invalid branch lengths are one error in both engines (#113)", {
  mk <- MkCharacters(mkCells, nState = 4, ordered = mkOrdered,
                     coding = "variable", nRateCat = 4)
  plain <- matrix(c(0, 1, 1, 0, 1), 5)
  for (bad in c(NaN, NA, Inf, -0.1)) {
    len <- replace(mkLengths, 2, bad)
    for (engine in c("cpp", "R")) {
      expect_error(MkLikelihood(mkTree, mk, len, alpha = 1, engine = engine),
                   "Branch length above node 2 is not a finite number >= 0")
      expect_error(MkLikelihood(mkTree, plain, len, engine = engine),
                   "Branch length above node 2 is not a finite number >= 0")
    }
  }
  # The root's length is ignored; a too-short vector is an error
  rootNaN <- replace(mkLengths, mkTree$root, NaN)
  for (engine in c("cpp", "R")) {
    Lik <- function(len) {
      MkLikelihood(mkTree, mk, len, alpha = 1, engine = engine)
    }
    expect_identical(Lik(rootNaN), Lik(mkLengths))
    expect_error(Lik(mkLengths[-1]), "one value per node")
  }
  expect_error(.MkCharactersCpp(mkTree, mk$partitions, mkLengths[-1], 1, FALSE),
               "one value per node")
  # A refused call leaves the per-chain handle as it was
  old <- .mkCharsCache[["env"]]
  on.exit(.mkCharsCache[["env"]] <- old)
  .mkCharsCache[["env"]] <- new.env()
  other <- mkLengths * 1.5
  first <- MkLikelihood(mkTree, mk, mkLengths, alpha = 1)
  expect_error(MkLikelihood(mkTree, mk, replace(other, 4, NaN), alpha = 1),
               "above node 4")
  expect_identical(MkLikelihood(mkTree, mk, mkLengths, alpha = 1), first)
  fresh <- .MkCharactersCpp(mkTree, mk$partitions, other, GammaRates(1), TRUE)
  expect_equal(MkLikelihood(mkTree, mk, other, alpha = 1), fresh,
               tolerance = 1e-12)
  # ... its rates and coding included: a refused call with other rates, then
  # the earlier call again, recomputes nothing
  MkLikelihood(mkTree, mk, other, alpha = 1)
  before <- .MkCache()$recomputed
  expect_error(MkLikelihood(mkTree, mk, replace(other, 4, -1), alpha = 5),
               "above node 4")
  expect_identical(MkLikelihood(mkTree, mk, other, alpha = 1), fresh)
  expect_identical(.MkCache()$recomputed, before)
})

test_that("A number with a leading zero is not a cell (#113)", {
  expect_error(MkCharacters(matrix(c("01", "1", "0"), 3)),
               "Cannot read character cell \"01\": .*\"\\{01\\}\"")
  expect_error(MkCharacters(matrix(c("0/01", "1", "0"), 3)), "\"0/01\"")
  expect_error(MkCharacters(matrix(c("00", "1", "0"), 3)), "\"00\"")
  ten <- MkCharacters(matrix(c("10", "0", "1/10"), 3), nState = 11)
  tip <- array(ten$partitions[[1]]$tip, c(11, 1, 3))
  expect_equal(which(tip[, 1, 1] == 1), 11)
  expect_equal(which(tip[, 1, 3] == 1), c(2, 11))
})

test_that("Row names are matched to the tree's tips when scored (#113)", {
  numPhylo <- mkPhylo
  numPhylo$tip.label <- as.character(1:5)
  numTree <- TempoTree(numPhylo)
  x <- matrix(c(0, 1, 1, 0, 1, 2, 0, 1, 1, 0), 5,
              dimnames = list(as.character(1:5), NULL))
  Mk <- function(m) {
    MkCharacters(m, nState = 3, ordered = c(FALSE, TRUE), coding = "variable",
                 nRateCat = 4)
  }
  mk <- Mk(x)
  perm <- c(3, 1, 2, 5, 4)
  permuted <- Mk(x[perm, , drop = FALSE])  # rows "3", "1", "2", "5", "4"
  expect_identical(rownames(x)[perm], c("3", "1", "2", "5", "4"))
  # Left by subsetting a data frame: whole numbers, not the tip labels
  subset <- Mk(`rownames<-`(x, c("17", "3", "5", "9", "2")))
  repeated <- Mk(`rownames<-`(x, c("1", "2", "3", "4", "4")))
  # On a tree labelled with whole numbers, near misses are errors (D1)
  typo <- Mk(`rownames<-`(x, c("3", "1", "2", "5", "6")))
  dup <- Mk(`rownames<-`(x, c("3", "1", "2", "5", "5")))
  padded <- Mk(`rownames<-`(x, c("03", "01", "02", "05", "04")))
  letters5 <- Mk(`rownames<-`(x, c("a", "b", "c", "d", "e")))
  twice <- Mk(`rownames<-`(x, c("a", "b", "f", "c", "c")))
  # Tip labels that are not numbers, in another order
  byName <- Mk(`rownames<-`(x, mkTree$tipLabel))
  byNameShuffled <- Mk(`rownames<-`(x, mkTree$tipLabel)[perm, , drop = FALSE])
  old <- .mkCharsCache[["env"]]
  on.exit(.mkCharsCache[["env"]] <- old)
  for (cache in c(FALSE, TRUE)) {
    for (engine in c("cpp", "R")) {
      Lik <- function(tree, m) {
        # A handle serves one MkCharacters object: a fresh one per call
        .mkCharsCache[["env"]] <- if (cache) new.env()
        MkLikelihood(tree, m, mkLengths, alpha = 0.7, engine = engine)
      }
      ref <- Lik(numTree, mk)
      what <- paste(engine, cache)
      expect_equal(Lik(numTree, permuted), ref, tolerance = 1e-14, info = what)
      expect_equal(Lik(mkTree, subset), ref, tolerance = 1e-14, info = what)
      expect_equal(Lik(mkTree, repeated), ref, tolerance = 1e-14, info = what)
      for (m in list(subset, repeated, typo, dup, padded, letters5)) {
        expect_error(Lik(numTree, m), "do not match the tree's tip labels",
                     info = what)
      }
      expect_error(Lik(mkTree, twice), "do not match", info = what)
      expect_equal(Lik(mkTree, byNameShuffled), Lik(mkTree, byName),
                   tolerance = 1e-14, info = what)
      expect_equal(Lik(mkTree, byName), ref, tolerance = 1e-14, info = what)
    }
  }
  # One handle, two trees of one shape whose tip labels are permuted: the
  # handle is rebuilt for the second order (D3)
  relabelled <- mkTree
  relabelled$tipLabel <- mkTree$tipLabel[perm]
  for (m in list(byName, byNameShuffled)) {
    .mkCharsCache[["env"]] <- NULL
    want <- vapply(list(mkTree, relabelled, mkTree), MkLikelihood, 0,
                   characters = m, lengths = mkLengths, alpha = 0.7)
    .mkCharsCache[["env"]] <- new.env()
    got <- vapply(list(mkTree, relabelled, mkTree), MkLikelihood, 0,
                  characters = m, lengths = mkLengths, alpha = 0.7)
    expect_equal(got, want, tolerance = 1e-14)
    expect_false(isTRUE(all.equal(want[[1]], want[[2]])))
  }
  # Scrambling the rows of a matrix without names changes the likelihood, so
  # the matches above are not vacuous
  .mkCharsCache[["env"]] <- old
  expect_false(isTRUE(all.equal(
    MkLikelihood(numTree, Mk(unname(x)[perm, , drop = FALSE]), mkLengths,
                 alpha = 0.7),
    MkLikelihood(numTree, mk, mkLengths, alpha = 0.7)
  )))
})

test_that("TempoMCMC() matches rows to tips once, at the start (#113)", {
  named <- `rownames<-`(mkCells, mkTree$tipLabel)
  priors <- c(TempoPriors()["theta"],
              rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
  Run <- function(cells) {
    set.seed(6)
    TempoMCMC(mkTree, mkModel, mkPar, priors, nIter = 4, nSlice = 4,
              characters = MkCharacters(cells, ordered = mkOrdered),
              moves = c(node = 1, tip = 1, branch = 1, shift = 1, nodeAge = 1),
              minAcceptance = 0)
  }
  ordered <- Run(named)
  inOrder <- logical(0)
  original <- .MatchTips
  local_mocked_bindings(.MatchTips = function(characters, tipLabel) {
    inOrder <<- c(inOrder, identical(characters[["tipLabel"]], tipLabel))
    original(characters, tipLabel)
  })
  shuffled <- Run(named[c(3, 1, 2, 5, 4), , drop = FALSE])
  expect_equal(shuffled$samples, ordered$samples, tolerance = 1e-12)
  # Reordered once, at entry; every likelihood call then finds the rows in order
  expect_equal(sum(!inOrder), 1)
  expect_gt(length(inOrder), 10)
})
