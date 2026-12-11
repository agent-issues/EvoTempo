# A grid fixed in log-tempo, grid = "x" (#146; dev/plans/xgrid.md)

xgPhylo <- structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                    c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4, root.edge = 0.6),
  class = "phylo")
xgTree <- TempoTree(xgPhylo)
xgRanged <- TempoTree(xgPhylo, ranges = cbind(c(0.2, 0, 0.5, 0.5, 0),
                                              c(2.5, 0, 3, 3.5, 0)))
xgPar <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.3, s = 1.3, rate = 0.4)

XgEngine <- function(engine, expr) {
  old <- options(EvoTempo.engine = engine)
  on.exit(options(old))
  expr
}

# A z-grid model, and the x-grid model on its image at `s`
XgZModel <- function(...) DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7, ...)
XgXModel <- function(s, location = "mean", ...) {
  offset <- if (location == "mean") s * s / 2 else 0
  DCETModel(nBin = 11, rho = 0.7, location = location, grid = "x",
            xRange = s * c(-2, 2) - offset, cover = 2, ...)
}

test_that("TempoGrid() with xRange fixes log-tempo and changes variable", {
  g1 <- TempoGrid(9, s = 1, xRange = c(-4, 2))
  g2 <- TempoGrid(9, s = 2, xRange = c(-4, 2))
  expect_identical(g1$x, g2$x)
  expect_equal(g2$x, seq(-4, 2, length.out = 9))
  expect_equal(g2$z, (g2$x + 2) / 2)
  expect_equal(g2$h, 0.75 / 2)
  expect_equal(g2$dx, 0.75)
  expect_equal(g2$space, "x")
  bm <- TempoGrid(9, s = 2, location = "bm", xRange = c(-4, 2))
  expect_equal(bm$z, bm$x / 2)
  # The z grid carries no x-grid fields
  expect_null(TempoGrid(9)$space)
  expect_null(TempoGrid(9)$dx)
  # SqRA: the stationary law is N(-s^2/2, s^2) on the fixed x grid
  for (alpha in c(1, 0)) {
    g <- TempoGrid(41, s = 1.7, xRange = c(-12, 7))
    p <- TempoEquilibrium(TempoGenerator(g, 0.05, alpha = alpha))$p
    gauss <- dnorm(g$x, -1.7^2 / 2, 1.7)
    expect_equal(p, gauss / sum(gauss), tolerance = 1e-12)
  }
  expect_error(TempoGrid(9, xRange = c(1, 0)), "xRange")
  expect_error(TempoGrid(9, xRange = c(-1, NA)), "xRange")
  expect_error(TempoGrid(9, xRange = "a"), "xRange")
})

test_that("DCETModel() validates the grid options", {
  expect_equal(DCETModel()$grid, "z")
  expect_null(DCETModel()$xRange)
  expect_null(DCETModel()$cover)
  m <- DCETModel(grid = "x", xRange = c(-16, 10), nBin = 87)
  expect_equal(m[c("grid", "xRange", "cover")],
               list(grid = "x", xRange = c(-16, 10), cover = 5))
  expect_error(DCETModel(grid = "x"), "needs `xRange`")
  expect_error(DCETModel(grid = "x", xRange = c(2, 1)), "xRange")
  expect_error(DCETModel(grid = "x", xRange = c(-1, 1), cover = -1), "cover")
  expect_error(DCETModel(grid = "x", xRange = c(-1, 1), cover = c(1, 2)), "cover")
  expect_error(DCETModel(grid = "w"))
  # A model saved before #146 has no `grid`: it is a z-grid model
  legacy <- XgZModel()
  legacy$grid <- NULL
  expect_equal(.GridSpace(legacy), "z")
  expect_identical(.Setup(xgPar, legacy), .Setup(xgPar, XgZModel()))
})

test_that("The x grid on the z grid's image gives the z grid's likelihoods", {
  s <- xgPar$s
  for (engine in c("cpp", "R")) {
    for (location in c("mean", "bm")) {
      for (scheme in c("sqra", "upwind", "central")) {
        for (start in c("root", "origin")) {
          zm <- XgZModel(location = location, scheme = scheme, start = start, delta = 1)
          xm <- XgXModel(s, location, scheme = scheme, start = start, delta = 1)
          setZ <- .Setup(xgPar, zm)
          setX <- .Setup(xgPar, xm)
          expect_equal(setX$grid$x, setZ$grid$x, tolerance = 1e-14)
          expect_equal(setX$Q, setZ$Q, tolerance = 1e-13)
          expect_equal(setX$prior, setZ$prior, tolerance = 1e-12)
          expect_equal(
            XgEngine(engine, TreeLikelihood(xgTree, xgPar, xm)),
            XgEngine(engine, TreeLikelihood(xgTree, xgPar, zm)), tolerance = 1e-10)
        }
      }
      # Joint likelihood of tree and one character (gamma = 1)
      zm <- XgZModel(location = location)
      xm <- XgXModel(s, location)
      expect_equal(
        XgEngine(engine, TreeLikelihood(xgTree, xgPar, xm, character = c(0, 1, 1, 0, 1))),
        XgEngine(engine, TreeLikelihood(xgTree, xgPar, zm, character = c(0, 1, 1, 0, 1))),
        tolerance = 1e-10)
    }
  }
})

test_that("The x grid on the z grid's image gives the z grid's augmented density", {
  s <- xgPar$s
  for (engine in c("cpp", "R")) {
    for (start in c("root", "origin")) {
      zm <- XgZModel(start = start)
      xm <- XgXModel(s, start = start)
      tree <- .ForModel(xgTree, zm)
      XgEngine(engine, {
        setZ <- .AddSlices(tree, .Precompute(tree, xgPar, zm), 4)
        setX <- .AddSlices(tree, .Precompute(tree, xgPar, xm), 4)
        msgZ <- .Messages(tree, setZ)
        msgX <- .Messages(tree, setX)
        expect_equal(.FrozenLikelihood(tree, setX, msgX, FALSE),
                     .FrozenLikelihood(tree, setZ, msgZ, FALSE), tolerance = 1e-10)
        set.seed(146)
        draw <- .SampleTree(tree, setZ, msgZ)
        expect_equal(.LogAugmented(tree, setX, draw$paths, draw$bin),
                     .LogAugmented(tree, setZ, draw$paths, draw$bin), tolerance = 1e-10)
        expect_equal(.CharacterLengths(tree, setX$grid$x, draw$paths, 0.4, 1),
                     .CharacterLengths(tree, setZ$grid$x, draw$paths, 0.4, 1),
                     tolerance = 1e-13)
      })
    }
  }
})

test_that("An s whose law the window does not hold is infeasible", {
  xm <- DCETModel(nBin = 11, rho = 0.7, grid = "x", xRange = c(-3, 2))
  # z from -2.5 to 2.5 at s = 1: inside +/- 5 sd fails
  expect_error(.Setup(replace(xgPar, "s", 1), xm), class = "infeasibleProposal")
  expect_error(TreeLikelihood(xgTree, replace(xgPar, "s", 1), xm), "does not hold")
  xm2 <- DCETModel(nBin = 11, rho = 0.7, grid = "x", xRange = c(-3, 2), cover = 2)
  expect_true(is.finite(TreeLikelihood(xgTree, replace(xgPar, "s", 1), xm2)))
  # At cover = 2 the lower edge needs s^2 / 2 + 2 s <= 3, so
  # s <= -2 + sqrt(10) = 1.162; the upper edge, (s - 2)^2 / 2 >= 0, always holds
  expect_error(.Setup(replace(xgPar, "s", 1.17), xm2), class = "infeasibleProposal")
  expect_silent(.Setup(replace(xgPar, "s", 1.16), xm2))
  # bm: the law N(0, s^2), z = x / s; at cover = 1.5 the upper edge needs
  # 2 / s >= 1.5, s <= 4 / 3
  bm <- DCETModel(nBin = 11, rho = 0.7, grid = "x", xRange = c(-3, 2), cover = 1.5,
                  location = "bm")
  expect_silent(.Setup(replace(xgPar, "s", 1.3), bm))
  expect_error(.Setup(replace(xgPar, "s", 1.4), bm), class = "infeasibleProposal")
  # Marginal MCMC rejects them: s never passes the edge
  set.seed(3)
  run <- MarginalMCMC(xgTree, xm2, replace(xgPar, "s", 1), TempoPriors()["s"],
                      nIter = 40)
  expect_true(all(run$s <= -2 + sqrt(10)))
  expect_gt(length(unique(run$s)), 1)
})

test_that("TempoMCMC() on an x grid keeps its caches (both engines)", {
  withr::local_envvar(EVOTEMPO_CACHE_CHECK = "1")
  set.seed(1)
  chars <- matrix(sample(0:1, 5 * 4, replace = TRUE), 5)
  # x in [-4, 3] at cover = 2 admits s <= -2 + sqrt(12) = 1.46
  model <- DCETModel(nBin = 15, rho = 0.7, grid = "x", xRange = c(-4, 3), cover = 2)
  priors <- c(TempoPriors()[c("lambda", "mu", "theta", "s")],
              rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
  start <- replace(xgPar, "s", 1)
  Run <- function(engine) {
    set.seed(2)
    TempoMCMC(xgRanged, model, start, priors, nIter = 15, burnin = 0, nSlice = 4,
              characters = chars,
              moves = c(tree = 1, node = 1, tip = 1, branch = 1, joint = 1,
                        shift = 1, nodeAge = 1, fossilAge = 1, slide = 1,
                        saJump = 1, fnpr = 1),
              minAcceptance = 0, engine = engine)
  }
  cpp <- Run("cpp")
  ref <- Run("R")
  expect_equal(cpp$samples, ref$samples, tolerance = 1e-7)
  expect_equal(cpp$acceptance, ref$acceptance)
  expect_identical(cpp$state$charLenAffected, "rate")
  expect_gt(length(unique(cpp$samples$s)), 1)
  expect_true(all(cpp$samples$s <= -2 + sqrt(12)))
  # The bins' log-tempo does not move with s
  expect_identical(cpp$state$set$grid$x, seq(-4, 3, length.out = 15))
  # With an origin and the start-age move
  mOrigin <- DCETModel(nBin = 15, rho = 0.7, grid = "x", xRange = c(-4, 3),
                       cover = 2, start = "origin")
  set.seed(4)
  run <- TempoMCMC(xgRanged, mOrigin, start, priors, nIter = 15, nSlice = 4,
                   characters = chars,
                   moves = c(branch = 1, shift = 1, nodeAge = 1, originAge = 1),
                   agePriors = list(origin = function(a) -a), minAcceptance = 0)
  expect_true(is.data.frame(run$samples))
  # On a z grid with gamma = 1, s still changes the character lengths
  zRun <- TempoMCMC(xgTree, XgZModel(), start, priors["s"], nIter = 1,
                    nSlice = 4, characters = chars, moves = c(branch = 1))
  expect_identical(zRun$state$charLenAffected, c("rate", "s"))
})

test_that("The shift move steps an x grid by its spacing", {
  model <- DCETModel(nBin = 15, rho = 0.7, grid = "x", xRange = c(-4, 3), cover = 2)
  tree <- .ForModel(xgTree, model)
  par <- replace(xgPar, "s", 1)
  set <- .AddSlices(tree, .Precompute(tree, par, model), 4)
  set.seed(5)
  draw <- .SampleTree(tree, set, .Messages(tree, set))
  st <- list(tree = tree, par = par, set = set, paths = draw$paths, bin = draw$bin)
  for (m in c(-1L, 1L)) {
    new <- .Shifted(st, m, model, c("lambda", "rate"))
    if (is.null(new)) next
    expect_equal(new$par$lambda, par$lambda * exp(-m * 0.5))
    expect_equal(new$par$rate, par$rate * exp(-m * 0.5))
    expect_equal(new$logJac, -2 * m * 0.5)
    # Character lengths are unchanged by the compensated shift
    expect_equal(.CharacterLengths(tree, set$grid$x, new$paths, new$par$rate, 1),
                 .CharacterLengths(tree, set$grid$x, draw$paths, par$rate, 1))
  }
})
