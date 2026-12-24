# ((a:2,(b:1.5,f:0):1.5):1,(c:1.2,d:3.3):0.7); a, c fossils; f sampled ancestor
pathTree <- TempoTree(structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                    c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4), class = "phylo"))
pathPar <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.3, s = 1)
pathModel <- DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7)

# Smaller Monte Carlo samples under coverage instrumentation
nMC <- if (identical(Sys.getenv("R_COVR"), "true")) 150 else 3000

ExpM <- function(A) {
  e <- eigen(A)
  Re(e$vectors %*% diag(exp(e$values)) %*% solve(e$vectors))
}

test_that("E and its integral are interpolated accurately", {
  set <- .Precompute(pathTree, pathPar, pathModel)
  at <- c(0.05, 0.77, 1.9, 3.95)
  exact <- ExtinctionProbability(at, set$Q, set$lambda, set$mu, set$psi, 0.7)
  approx <- t(vapply(at, function(a) .EVector(set$eg, a), numeric(11)))
  expect_equal(approx, exact, tolerance = 1e-8)
  # G is the integral of E
  k <- 4
  G <- .Hermite(set$eg, 2.5, k) - .Hermite(set$eg, 0.3, k)
  E <- function(a) vapply(a, function(x) .Hermite(set$eg, x, k, "E"), 0)
  expect_equal(G, integrate(E, 0.3, 2.5, rel.tol = 1e-10)$value, tolerance = 1e-8)
})

test_that("Survival terms follow the conditioning", {
  extant <- .Precompute(pathTree, pathPar, pathModel)
  noPsi <- pathPar
  noPsi$psi <- 0
  ultra <- TempoTree(structure(list(edge = rbind(c(3, 1), c(3, 2)),
                                    edge.length = c(2, 2), tip.label = c("a", "b"),
                                    Nnode = 1), class = "phylo"))
  a <- .Precompute(ultra, noPsi, pathModel)
  expect_equal(a$survive, (1 - ExtinctionProbability(2, a$Q, a$lambda, a$mu, 0, 0.7)[1, ])^2,
               tolerance = 1e-8)
  surv <- pathModel
  surv$condition <- "survival"
  b <- .Precompute(pathTree, pathPar, surv)
  expect_true(all(b$survive > extant$survive))
  surv$condition <- "none"
  expect_equal(.Precompute(pathTree, pathPar, surv)$survive, rep(1, 11))
})

test_that("Bridges have the endpoint-conditioned Laplace transform (rung 4c)", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  s <- 2
  span <- 0.8
  sl <- set$slices[[s]]
  G <- .AddDiag(set$Q, 2 * set$lambda * sl$eBar - set$sigma)
  clock <- exp(set$grid$x)
  set.seed(1)
  for (ends in list(c(6, 6), c(5, 8))) {
    bridges <- replicate(nMC, .Bridge(set, s, span, ends[1], ends[2]),
                         simplify = FALSE)
    expect_true(all(vapply(bridges, function(br) {
      identical(br$k[c(1, length(br$k))], as.numeric(ends)) ||
        identical(br$k[c(1, length(br$k))], as.integer(ends))
    }, TRUE)))
    expect_true(all(vapply(bridges, function(br) all(abs(diff(br$k)) == 1), TRUE)))
    ell <- vapply(bridges, function(br) sum(clock[br$k] * diff(c(0, br$t, span))), 0)
    for (u in c(0.5, 2)) {
      expected <- ExpM((G - u * diag(clock)) * span)[ends[1], ends[2]] /
        ExpM(G * span)[ends[1], ends[2]]
      expect_equal(mean(exp(-u * ell)), expected, tolerance = 4 * sd(exp(-u * ell)) / sqrt(nMC) / expected)
    }
  }
  # Frozen transfer matches the matrix exponential
  expect_equal(.SliceExp(set, s, span), ExpM(G * span), tolerance = 1e-10)
})

test_that("Exact / frozen importance weights recover the marginal likelihood", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 8)
  msg <- .Messages(pathTree, set)
  exact <- TreeLikelihood(pathTree, pathPar, pathModel)
  frozen <- .FrozenLikelihood(pathTree, set, msg)
  expect_lt(abs(exact - frozen), 0.01)
  set.seed(2)
  maps <- SampleTempoPaths(pathTree, pathPar, pathModel, n = 60, nSlice = 8)
  expect_equal(maps$logLik, exact, tolerance = 5 * sd(exp(maps$logWeight)) / sqrt(60))
  expect_equal(dim(maps$occupancy), c(60, 11))
  expect_equal(rowSums(maps$occupancy), rep(sum(pathTree$age[pathTree$parent[.PathNodes(pathTree)]] -
                                                  pathTree$age[.PathNodes(pathTree)]), 60))
  # A sampled configuration has the stated bins at its path ends
  draw <- .SampleTree(pathTree, set, msg)
  for (v in .PathNodes(pathTree)) {
    path <- draw$paths[[v]]
    expect_equal(path$k[[1]], draw$bin[[pathTree$parent[[v]]]])
    expect_equal(path$k[[length(path$k)]], draw$bin[[v]])
    expect_true(all(diff(c(pathTree$age[[pathTree$parent[[v]]]], path$t,
                           pathTree$age[[v]])) <= 0))
  }
  expect_equal(draw$bin[3], draw$bin[8]) # Sampled ancestor shares its node's bin
  expect_true(is.finite(.LogAugmented(pathTree, set, draw$paths, draw$bin)))
  # Joint conditioning
  joint <- pathModel
  joint$joint <- TRUE
  setJ <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, joint), 8)
  msgJ <- .Messages(pathTree, setJ)
  expect_lt(abs(TreeLikelihood(pathTree, pathPar, joint) -
                  .FrozenLikelihood(pathTree, setJ, msgJ, TRUE)), 0.01)
  drawJ <- .SampleTree(pathTree, setJ, msgJ)
  expect_true(is.finite(.LogAugmented(pathTree, setJ, drawJ$paths, drawJ$bin)))
})

test_that("Path moves leave the exact conditional law invariant", {
  set.seed(3)
  # 40 iterations also under coverage, so that the check below keeps its power
  run <- TempoMCMC(pathTree, pathModel, pathPar, list(), nIter = 40, nSlice = 6,
                   moves = c(tree = 0, node = 2, tip = 2, branch = 2))
  expect_true(all(run$acceptance[c("node", "tip", "branch")] > 0.9))
  st <- run$state
  for (v in .PathNodes(pathTree)) {
    path <- st$paths[[v]]
    expect_equal(path$k[[1]], st$bin[[pathTree$parent[[v]]]])
    expect_equal(path$k[[length(path$k)]], st$bin[[v]])
  }
  expect_equal(st$bin[3], st$bin[8])
  # Mean log-tempo agrees with importance-weighted FFBS draws
  maps <- SampleTempoPaths(pathTree, pathPar, pathModel, n = nMC / 30, nSlice = 6)
  w <- exp(maps$logWeight - max(maps$logWeight))
  expect_lt(abs(mean(run$samples$meanX) - sum(w * maps$meanX) / sum(w)), 1)
})

test_that("TempoMCMC() updates parameters and records summaries", {
  set.seed(4)
  priors <- TempoPriors()[c("lambda", "theta")]
  priors$s <- function(x) stats::dunif(x, 0.5, 1.5, log = TRUE)
  run <- TempoMCMC(pathTree, pathModel, pathPar, priors, nIter = 6, burnin = 20,
                   thin = 2, nSlice = 4, moves = c(tree = 1))
  expect_equal(nrow(run$samples), 3)
  expect_named(run$samples[1:6], c("lambda", "theta", "s", "logPost", "rootBin", "meanX"))
  expect_false("charLL" %in% names(run$samples))
  expect_equal(ncol(run$branchX), length(.PathNodes(pathTree)))
  expect_gt(run$burninAcceptance[["tree"]], 0.9)
  fixed <- TempoMCMC(pathTree, pathModel, pathPar, priors, nIter = 2, nSlice = 4,
                     updateParameters = FALSE)
  expect_equal(fixed$samples$lambda, rep(0.5, 2))
  origin <- pathModel
  origin$start <- "origin"
  expect_error(TempoMCMC(pathTree, origin, pathPar, priors, nIter = 1), "root")
})

test_that("MarginalMCMC() samples parameters", {
  set.seed(5)
  priors <- TempoPriors()["lambda"]
  out <- MarginalMCMC(pathTree, pathModel, pathPar, priors, nIter = 4,
                      burnin = 20, thin = 2)
  expect_equal(dim(out), c(2, 2))
  expect_true(all(is.finite(out$logLik)))
  expect_error(TempoPriors(c(a = 1), c(b = 1)), "same parameters")
})

test_that("Path moves reject when the character likelihood forbids them", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  msg <- .Messages(pathTree, set)
  set.seed(6)
  d <- .SampleTree(pathTree, set, msg)
  st <- list(tree = pathTree, par = pathPar, set = set, msg = msg,
             paths = d$paths, bin = d$bin, charLL = 0)
  res <- .PathMove("branch", st, function(...) -Inf)
  expect_false(res$accepted)
  expect_identical(res$state$paths, st$paths)
})

test_that("Infeasible bridges are signalled and their moves rejected", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  expect_error(.Bridge(set, 1, 1e-9, 1, 11), class = "infeasibleProposal")
  # Whether a near-zero-length bridge underflows depends on round-off, so
  # force the infeasible draw to test the rejection path deterministically
  msg <- .Messages(pathTree, set)
  set.seed(6)
  d <- .SampleTree(pathTree, set, msg)
  st <- list(tree = pathTree, par = pathPar, set = set, msg = msg,
             paths = d$paths, bin = d$bin, charLL = 0)
  local_mocked_bindings(.SampleBranch = function(...) .Infeasible())
  res <- .PathMove("branch", st, function(...) 0)
  expect_false(res$accepted)
  expect_identical(res$state$paths, st$paths)
})

stiffTree <- TempoTree(structure(
  list(
    edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
    edge.length = c(4, 4, 4, 8),
    tip.label = c("a", "b", "c"),
    Nnode = 2
  ),
  class = "phylo"
))
# Budd & Mann's location: its top bins sit 3s above x = 0, which is stiff
stiffModel <- DCETModel(
  nBin = 16, zRange = c(-3, 3), rho = 0.5, beta = 1, gamma = 0,
  location = "bm"
)
okPar <- list(lambda = 0.47, mu = 0.136, psi = 0.029, theta = 0.306, s = 0.84)
# Top-bin rates too stiff for the C++ E solver
stiffPar <- replace(okPar, "s", 12)
flat <- list(s = function(x) 0)

test_that("Both engines match a quadruple-precision solution (#59)", {
  # Reference: an independent solver in __float128 arithmetic, converged to 3e-8
  # or better (issue #59)
  meanModel <- DCETModel(nBin = 16, zRange = c(-3, 3), rho = 0.5, beta = 1, gamma = 0)
  for (engine in c("cpp", "R")) {
    LogLik <- function(s, model) {
      TreeLikelihood(stiffTree, replace(okPar, "s", s), model, engine = engine)
    }
    expect_equal(LogLik(8, stiffModel), -6.52668677449854, tolerance = 1e-8)
    expect_equal(LogLik(0.84, meanModel), -8.02362914288344, tolerance = 1e-8)
    expect_equal(LogLik(8, meanModel), -11.1959733734417, tolerance = 1e-8)
  }
  # Where only the R engine solves, the equilibrium root prior was wrong
  expect_equal(TreeLikelihood(stiffTree, stiffPar, stiffModel, engine = "R"),
               -6.12096, tolerance = 1e-6)
})

test_that("A failed E solve is an infeasible proposal, but not at the start", {
  expect_error(
    .Precompute(stiffTree, stiffPar, stiffModel),
    "ODE solver failed", class = "infeasibleProposal"
  )
  other <- tryCatch(.SolverInfeasible(stop("Other")), error = identity)
  expect_s3_class(other, "simpleError")
  expect_false(inherits(other, "infeasibleProposal"))
  expect_error(
    TempoMCMC(stiffTree, stiffModel, stiffPar, flat, nIter = 1, nSlice = 4),
    "ODE solver failed"
  )
  expect_error(
    MarginalMCMC(stiffTree, stiffModel, stiffPar, flat, nIter = 1),
    "ODE solver failed"
  )
})

test_that("A solve that cannot take its first step is infeasible in the R engine", {
  model <- DCETModel(nBin = 26, zRange = c(-5, 5), location = "bm")
  par <- list(lambda = 0.47, mu = 0.136, theta = 0.01, s = 100)
  withr::with_options(list(EvoTempo.engine = "R"), capture.output(
    expect_error(.Precompute(stiffTree, par, model), "^ODE solver failed$",
                 class = "infeasibleProposal")
  ))
  # Other errors pass unchanged
  expect_error(
    .Integrate(1, 1, function(t, y) stop("Other"), function(t, y) matrix(0), 1e-8, 1e-8),
    "^Other$"
  )
})

test_that("Every solve in .Precompute() can signal an infeasible proposal", {
  WithR <- function(expr) {
    old <- options(EvoTempo.engine = "R")
    on.exit(options(old))
    expr
  }
  with_mocked_bindings(
    expect_error(
      WithR(.Precompute(stiffTree, okPar, stiffModel)),
      "ODE solver failed", class = "infeasibleProposal"
    ),
    .Integrate = function(...) stop("ODE solver failed")
  )
  # Extant conditioning with fossils solves for E once more; the .Integrate
  # mock is gone, so the R engine reaches this solve too
  calls <- 0
  local_mocked_bindings(ExtinctionProbability = function(...) {
    calls <<- calls + 1
    stop("ODE solver failed")
  })
  for (engine in c("cpp", "R")) {
    withr::with_options(list(EvoTempo.engine = engine), expect_error(
      .Precompute(stiffTree, okPar, stiffModel),
      "ODE solver failed", class = "infeasibleProposal"
    ))
  }
  expect_equal(calls, 2)
})

test_that("A real failed R-engine solve is an infeasible proposal", {
  # Unmocked, so a change to the solver's message cannot pass unnoticed
  set <- withr::with_options(list(EvoTempo.engine = "R"),
                             .Precompute(stiffTree, okPar, stiffModel))
  withr::local_options(EvoTempo.engine = "R")
  expect_error(
    suppressWarnings(.EGrid(set$Q, set$lambda * NaN, set$mu, set$psi, 0.5, 8)),
    "ODE solver failed", class = "infeasibleProposal"
  )
})

test_that(".ParameterSweep() rejects an infeasible target as a zero density", {
  Sweep <- function(Target) {
    set.seed(2)
    sweep <- .ParameterSweep(okPar, flat, c(s = 1), list(value = 0), Target)
    c(sweep, u = runif(1))
  }
  infeasible <- Sweep(function(...) .Infeasible("ODE solver failed"))
  expect_identical(infeasible, Sweep(function(...) list(value = -Inf)))
  expect_false(infeasible$accepted[["s"]])
})

test_that("MarginalMCMC() rejects a parameter whose solve fails", {
  # Where the real solver fails varies by platform: fix the threshold instead
  local_mocked_bindings(TreeLikelihood = function(tree, par, ...) {
    if (par[["s"]] > 1) stop("ODE solver failed")
    -1
  })
  set.seed(7) # First proposal: s = 1.37
  run <- MarginalMCMC(stiffTree, stiffModel, okPar, flat, nIter = 1)
  expect_equal(run$s, okPar[["s"]])
  expect_equal(run$logLik, -1)
})

test_that(".JointSweep() rejects a parameter whose E solve fails", {
  set <- .AddSlices(stiffTree, .Precompute(stiffTree, okPar, stiffModel), 4)
  msg <- .Messages(stiffTree, set)
  set.seed(3)
  d <- .SampleTree(stiffTree, set, msg)
  st <- list(tree = stiffTree, par = okPar, set = set, msg = msg,
             paths = d$paths, bin = d$bin, charLL = 0)
  seed <- .Random.seed
  Rewind <- function() assign(".Random.seed", seed, envir = globalenv())
  # Step size that proposes s = 12 from the next random number
  step <- c(s = log(12 / 0.84) / (runif(1) - 0.5))
  Rewind()
  res <- .JointSweep(st, flat, step, stiffModel, 4, function(...) 0)
  u <- runif(1)
  expect_false(res$accepted[["s"]])
  expect_identical(res$state, st)
  Rewind()
  expect_identical(runif(2)[[2]], u)
})

test_that(".Sample1() draws in proportion and rejects empty weights", {
  set.seed(9)
  draws <- vapply(1:4000, function(i) .Sample1(c(0.2, 0, 0.5, 0.3)), 0L)
  expect_equal(as.vector(table(factor(draws, 1:4))) / 4000, c(0.2, 0, 0.5, 0.3),
               tolerance = 0.1)
  expect_equal(.Sample1(5), 1L)
  expect_error(.Sample1(c(0, -1e-18)), "No positive", class = "infeasibleProposal")
  expect_error(.Sample1(c(NaN, 1)), "No positive")
})

test_that("The augmented density is zero for trees outside the conditioning", {
  fossilSide <- TempoTree(structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
                                         edge.length = c(1, 2, 2, 1),
                                         tip.label = c("a", "b", "c"), Nnode = 2),
                                    class = "phylo"),
                          tipType = c("extant", "extant", "fossil"))
  set <- .AddSlices(fossilSide, .Precompute(fossilSide, pathPar, pathModel), 4)
  d <- .SampleTree(fossilSide, set, .Messages(fossilSide, set))
  expect_equal(.LogAugmented(fossilSide, set, d$paths, d$bin), -Inf)
})

test_that(".SetKey() identifies sets by E parameters and node ages", {
  noPsi <- pathPar[setdiff(names(pathPar), "psi")]
  expect_identical(.SetKey(pathTree, noPsi), .SetKey(pathTree, c(noPsi, psi = 0)))
  set <- .Precompute(pathTree, pathPar, pathModel)
  expect_true(.SameSet(set, pathTree, c(pathPar, rate = 2)))
  expect_false(.SameSet(set, pathTree, modifyList(pathPar, list(theta = 1))))
  moved <- pathTree
  v <- pathTree$postorder[[1]]
  moved$age[v] <- moved$age[v] * 0.99
  expect_false(.SameSet(set, moved, pathPar))
})




# Bridge spectral floor (#136).  Engineered eigenvector perturbations expose
# the floor without relying on build-dependent sign of round-off.

# T1 (positive-noise sum is rejected).  K=11 fixture; 1 unit = K * eps =
# 2.44e-15.  Verifier-measured natural round-off of the bare spectral sum
# on this fixture is at most 0.17 units in absolute value across all hops
# of the a=1..11 random walk toward j=5 (and at most 0.114 units in the
# verifier's 3.1-million-call production sweep with a 200-bit reference).
# Perturb V[c, ] <- V[c, ] + delta * V[j, ] for every c != j with
# delta = +/- 1 * unit so the engineered bare sum sits at +1 unit
# (well above natural round-off) but below the floor of 4 units.  Expect
# infeasibleProposal in both engines.
test_that("Spectral floor rejects positive-noise bridges (#136 T1)", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  V <- set[["slices"]][[1L]][["vectors"]]
  K <- length(set[["prior"]])
  unit <- K * .Machine$double.eps  # = 2.44e-15
  j <- 5L
  for (delta_units in c(1, -1)) {
    delta <- delta_units * unit
    perturbed <- set
    V2 <- V
    for (c_ in seq_len(K)) if (c_ != j) V2[c_, ] <- V[c_, ] + delta * V[j, ]
    perturbed[["slices"]][[1L]][["vectors"]] <- V2
    for (seed in 1:5) {
      set.seed(seed)
      withr::with_options(list(EvoTempo.engine = "R"),
        expect_error(.Bridge(perturbed, 1L, 1e-9, 1L, j),
                     class = "infeasibleProposal"))
      set.seed(seed)
      withr::with_options(list(EvoTempo.engine = "cpp"),
        expect_error(.Bridge(perturbed, 1L, 1e-9, 1L, j),
                     class = "infeasibleProposal"))
    }
  }
})

# T2 (resolvable sum is kept).  Same perturbation layout, delta = +40 units.
# Above the floor by 10x.  Expect a path; engines agree.
test_that("Bridges above the spectral floor are kept and engines agree (#136 T2)", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  V <- set[["slices"]][[1L]][["vectors"]]
  K <- length(set[["prior"]])
  unit <- K * .Machine$double.eps
  j <- 5L
  perturbed <- set
  V2 <- V
  for (c_ in seq_len(K)) if (c_ != j) V2[c_, ] <- V[c_, ] + 40 * unit * V[j, ]
  perturbed[["slices"]][[1L]][["vectors"]] <- V2
  for (seed in 1:5) {
    set.seed(seed)
    bR <- withr::with_options(list(EvoTempo.engine = "R"),
                              .Bridge(perturbed, 1L, 1e-9, 1L, j))
    set.seed(seed)
    bC <- withr::with_options(list(EvoTempo.engine = "cpp"),
                              .Bridge(perturbed, 1L, 1e-9, 1L, j))
    expect_type(bR, "list")
    expect_equal(bR, bC, tolerance = 1e-9)
  }
})

# T3 (floor is on the bare sum, not the prefactored weight).  Same layout,
# delta = +6 units.  The first-hop prefactor Q[a, c] * hp[j] / hp[c] is
# about 0.49, so pre * bareSum is about 2.95 units (below the floor of 4).
# Patched keeps (floors only the bare sum); a mutant that floors the
# prefactored weight zeroes the first hop and reports infeasible.
test_that("Spectral floor is on the bare sum, not the prefactored weight (#136 T3)", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  V <- set[["slices"]][[1L]][["vectors"]]
  K <- length(set[["prior"]])
  unit <- K * .Machine$double.eps
  j <- 5L
  perturbed <- set
  V2 <- V
  for (c_ in seq_len(K)) if (c_ != j) V2[c_, ] <- V[c_, ] + 6 * unit * V[j, ]
  perturbed[["slices"]][[1L]][["vectors"]] <- V2
  set.seed(1)
  bR <- withr::with_options(list(EvoTempo.engine = "R"),
                            .Bridge(perturbed, 1L, 1e-9, 1L, j))
  set.seed(1)
  bC <- withr::with_options(list(EvoTempo.engine = "cpp"),
                            .Bridge(perturbed, 1L, 1e-9, 1L, j))
  expect_type(bR, "list")
  expect_type(bC, "list")
})

# T4 (the floor is factor 4, not a larger factor): delta = +20 units sits
# above the factor-4 floor but below a factor-100 floor.  Patched (factor
# 4) keeps and returns a path; a build with factor 100 floors and reports
# infeasible (verifier-measured production evidence that factor 100 was
# too generous).
test_that("Spectral floor factor is 4, not a larger value (#136 T4)", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  V <- set[["slices"]][[1L]][["vectors"]]
  K <- length(set[["prior"]])
  unit <- K * .Machine$double.eps
  j <- 5L
  perturbed <- set
  V2 <- V
  for (c_ in seq_len(K)) if (c_ != j) V2[c_, ] <- V[c_, ] + 20 * unit * V[j, ]
  perturbed[["slices"]][[1L]][["vectors"]] <- V2
  for (seed in 1:5) {
    set.seed(seed)
    bR <- withr::with_options(list(EvoTempo.engine = "R"),
                              .Bridge(perturbed, 1L, 1e-9, 1L, j))
    set.seed(seed)
    bC <- withr::with_options(list(EvoTempo.engine = "cpp"),
                              .Bridge(perturbed, 1L, 1e-9, 1L, j))
    expect_type(bR, "list")
    expect_equal(bR, bC, tolerance = 1e-9)
  }
})

# #136: `.FrozenLikelihood()` returns -Inf (no warning) when the prior-weighted
# sum is not > 0 (rather than log()-ing the sum and emitting 'NaNs produced').
# Reproduces the pattern captured on cc-hym/b1g0_run1 job 19639461 at seed
# 90003 (see numerics-136.md).
test_that("Non-positive prior-weighted sums give -Inf and no warning (#136)", {
  base_set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  msg <- .Messages(pathTree, base_set)
  K <- length(base_set[["prior"]])
  top <- rep(1e-50, K); top[1L] <- 1
  neg_idx <- c(2L, K - 1L, K)
  top[neg_idx] <- -1e-16
  msg2 <- msg
  msg2[["top"]] <- top
  msg2[["logScale"]] <- 0
  new_set <- base_set
  new_prior <- rep(1e-200, K); new_prior[neg_idx] <- 0.3
  new_prior <- new_prior / sum(new_prior)
  new_set[["prior"]] <- new_prior
  warned <- FALSE
  h <- function(w) { if (grepl("NaNs produced", conditionMessage(w))) warned <<- TRUE
                     invokeRestart("muffleWarning") }
  local_mocked_bindings(.StartMessage = function(tree, msg) msg[["top"]])
  val_R <- withCallingHandlers(
    withr::with_options(list(EvoTempo.engine = "R"),
      .FrozenLikelihood(pathTree, new_set, msg2, FALSE)), warning = h)
  expect_identical(val_R, -Inf)
  expect_false(warned)
})

# #136 (PathMove acceptance): a non-finite logRatio must reject rather than
# error (every other acceptance site already does this via is.finite guard).
test_that("A non-finite logRatio in .PathMove rejects, not errors (#136)", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  msg <- .Messages(pathTree, set)
  set.seed(6)
  d <- .SampleTree(pathTree, set, msg)
  st <- list(tree = pathTree, par = pathPar, set = set, msg = msg,
             paths = d$paths, bin = d$bin, charLL = 0)
  expect_no_error({
    res <- .PathMove("branch", st, function(...) NaN)
  })
  expect_false(res$accepted)
})

# .CacheCheck() (R/MCMC.R) stops on each kind of stale cache; it is a no-op
# when the augmented likelihood has not been cached yet.
test_that(".CacheCheck() reports each kind of stale cache", {
  withr::local_envvar(EVOTEMPO_CACHE_CHECK = "1")
  par <- c(pathPar, rate = 0.5)
  set <- .AddSlices(pathTree, .Precompute(pathTree, par, pathModel), 4)
  msg <- .Messages(pathTree, set)
  set.seed(31)
  d <- .SampleTree(pathTree, set, msg)
  mk <- MkCharacters(matrix(c(0L, 1L, 0L, 1L, 1L, 1L, 0L, 0L, 1L, 0L), 5),
                     nState = 2)
  lengths <- .CharacterLengths(pathTree, set[["grid"]][["x"]], d[["paths"]],
                               par[["rate"]], pathModel[["gamma"]])
  st <- list(tree = pathTree, par = par, set = set, msg = msg,
             paths = d[["paths"]], bin = d[["bin"]],
             augLL = .LogAugmented(pathTree, set, d[["paths"]], d[["bin"]]),
             charLL = MkLikelihood(pathTree, mk, lengths, 2L))
  expect_null(.CacheCheck(st, pathModel, mk, 2L, FALSE))
  noAug <- st
  noAug[["augLL"]] <- NULL
  expect_null(.CacheCheck(noAug, pathModel, mk, 2L, FALSE))
  # Between path moves augLL is missing; the rest is still checked
  noAug[["charLL"]] <- st[["charLL"]] + 1
  expect_error(.CacheCheck(noAug, pathModel, mk, 2L, FALSE), "st\\$charLL")
  badAug <- st
  badAug[["augLL"]] <- st[["augLL"]] + 1
  expect_error(.CacheCheck(badAug, pathModel, mk, 2L, FALSE), "st\\$augLL")
  badChar <- st
  badChar[["charLL"]] <- st[["charLL"]] + 1
  expect_error(.CacheCheck(badChar, pathModel, mk, 2L, FALSE), "st\\$charLL")
  noSlice <- st
  noSlice[["set"]][["slices"]][2] <- list(NULL)
  expect_error(.CacheCheck(noSlice, pathModel, NULL, 2L, FALSE), "lacks slices 2")
  badMsg <- st
  badMsg[["msg"]][["logScale"]] <- badMsg[["msg"]][["logScale"]] + 1
  expect_error(.CacheCheck(badMsg, pathModel, NULL, 2L, FALSE), "st\\$msg")
})

# #136: the joint branch of .FrozenLikelihood() and both conditioning branches
# of the R .LogAugmented() return -Inf when their sum is not positive.
test_that("Non-positive conditioning sums give -Inf (#136, joint and R engine)", {
  set <- .AddSlices(pathTree, .Precompute(pathTree, pathPar, pathModel), 4)
  msg <- .Messages(pathTree, set)
  K <- length(set[["prior"]])
  local_mocked_bindings(.StartMessage = function(tree, msg) rep(-1e-16, K))
  expect_identical(.FrozenLikelihood(pathTree, set, msg, joint = TRUE), -Inf)
  set.seed(32)
  d <- .SampleTree(pathTree, set, msg)
  for (joint in c(TRUE, FALSE)) {
    s0 <- set
    s0[["joint"]] <- joint
    s0[["survive"]] <- rep(0, K)
    expect_identical(withr::with_options(
      list(EvoTempo.engine = "R"),
      .LogAugmented(pathTree, s0, d[["paths"]], d[["bin"]])), -Inf)
  }
})
