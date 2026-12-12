# The C++ engine against the R reference.  Fixtures as test-Paths.R:
# ((a:2,(b:1.5,f:0):1.5):1,(c:1.2,d:3.3):0.7); a, c fossils; f sampled ancestor
enginePhylo <- structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                    c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4, root.edge = 0.6),
  class = "phylo")
engineTree <- TempoTree(enginePhylo)
# Fossil ages uncertain, so that every tree move has candidates
engineRanged <- TempoTree(
  enginePhylo,
  ranges = cbind(c(0.2, 0, 0.5, 0.5, 0), c(2.5, 0, 3, 3.5, 0))
)
enginePar <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.3, s = 1,
                  rate = 0.4)
engineModel <- DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7)

# Run `expr` with the given engine
WithEngine <- function(engine, expr) {
  old <- options(EvoTempo.engine = engine)
  on.exit(options(old))
  expr
}

test_that("TempoEngine() validates its choice", {
  expect_equal(TempoEngine("R"), "R")
  expect_equal(WithEngine("R", TempoEngine()), "R")
  expect_equal(WithEngine(NULL, TempoEngine()), "cpp")
  expect_error(TempoEngine("fortran"))
})

test_that("Extinction probabilities agree between engines", {
  for (grid in list(c(16, 3), c(26, 5))) {
    g <- TempoGrid(grid[1], c(-grid[2], grid[2]), 1.3)
    Q <- TempoGenerator(g, 0.8)
    r <- BinRates(g, 0.5, 0.2, 0.1)
    times <- c(0, 0.1, 0.1, 2, 7.5)
    cpp <- ExtinctionProbability(times, Q, r$lambda, r$mu, r$psi, 0.6, engine = "cpp")
    ref <- ExtinctionProbability(times, Q, r$lambda, r$mu, r$psi, 0.6, engine = "R")
    expect_equal(cpp, ref, tolerance = 1e-9)
    expect_equal(cpp[1, ], rep(0.4, grid[1]))
  }
  expect_error(ExtinctionProbability(c(2, 1), Q, 1, 0.5), "sorted")
})

test_that("Both engines solve the stiff top-bin rates of a large s", {
  # At s = 12 the top bins have rates of 2e15, whose initial transient needs
  # steps of ~1e-18
  model <- DCETModel(nBin = 16, zRange = c(-3, 3), rho = 0.5, beta = 1, gamma = 0)
  par <- list(lambda = 0.47, mu = 0.136, psi = 0.029, theta = 0.306, s = 12)
  set <- .Setup(par, model)
  Grid <- function(engine) {
    WithEngine(engine, .EGrid(set$Q, set$lambda, set$mu, set$psi, 0.5, 8))
  }
  cpp <- Grid("cpp")
  ref <- Grid("R")
  expect_equal(cpp$E, ref$E, tolerance = 1e-8)
  expect_equal(cpp$G, ref$G, tolerance = 1e-8)
  times <- c(0, 1e-9, 0.5, 8)
  expect_equal(
    ExtinctionProbability(times, set$Q, set$lambda, set$mu, set$psi, 0.5, engine = "cpp"),
    ExtinctionProbability(times, set$Q, set$lambda, set$mu, set$psi, 0.5, engine = "R"),
    tolerance = 1e-8
  )
})

test_that("Tree likelihoods agree between engines", {
  for (cond in c("extant", "survival", "none")) {
    for (start in c("root", "origin")) {
      for (joint in c(FALSE, TRUE)) {
        model <- engineModel
        model[c("condition", "start", "joint", "removal")] <-
          list(cond, start, joint, if (joint) 0.3 else 0)
        cpp <- TreeLikelihood(engineTree, enginePar, model, engine = "cpp")
        ref <- TreeLikelihood(engineTree, enginePar, model, engine = "R")
        expect_equal(cpp, ref, tolerance = 1e-9)
      }
    }
  }
  # Solver counters (profiling) record the steps taken, then reset
  invisible(.SolverCountsCpp())
  TreeLikelihood(engineTree, enginePar, engineModel, engine = "cpp")
  counts <- .SolverCountsCpp()
  expect_gt(counts[["steps"]], 0)
  expect_gte(counts[["newton"]], counts[["steps"]])
  expect_equal(.SolverCountsCpp()[["steps"]], 0)
  # Stiff generator: high tempo at the edges of a wide grid
  stiff <- DCETModel(nBin = 26, zRange = c(-5, 5), rho = 0.7)
  par <- replace(enginePar, c("theta", "s"), list(1, 1.5))
  expect_equal(TreeLikelihood(engineTree, par, stiff, engine = "cpp"),
               TreeLikelihood(engineTree, par, stiff, engine = "R"),
               tolerance = 1e-9)
  # Product space with one character, including an unknown state
  chr <- c(0, 1, NA, 1, 0)
  expect_equal(
    TreeLikelihood(engineTree, enginePar, engineModel, character = chr,
                   engine = "cpp"),
    TreeLikelihood(engineTree, enginePar, engineModel, character = chr,
                   engine = "R"),
    tolerance = 1e-9)
})

test_that("Pruning with a dense generator agrees between engines", {
  set.seed(1)
  K <- 7
  Q <- matrix(runif(K * K), K)
  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  prior <- runif(K)
  prior <- prior / sum(prior)
  lam <- runif(K, 0.3, 0.8)
  Prune <- function(engine) {
    WithEngine(engine, .PruneTree(engineTree, Q, lam, 0.2, 0.1, 0.6, 0.4, prior,
                                  "survival", FALSE, "origin"))
  }
  expect_equal(Prune("cpp"), Prune("R"), tolerance = 1e-9)
  # A zero likelihood (extant tip, rho = 0)
  for (engine in c("cpp", "R")) {
    expect_equal(WithEngine(engine, .PruneTree(engineTree, Q, lam, 0.2, 0.1, 0, 0,
                                               prior, "none", FALSE, "root")),
                 -Inf)
  }
})

test_that("E grids and frozen messages agree between engines", {
  setR <- WithEngine("R", .AddSlices(engineTree, .Precompute(engineTree, enginePar, engineModel), 6))
  setC <- WithEngine("cpp", .AddSlices(engineTree, .Precompute(engineTree, enginePar, engineModel), 6))
  # lsode's error at these tolerances exceeds that of the C++ solver; dE
  # amplifies it by the generator's rates
  expect_equal(setC$eg[c("ages", "E", "G")], setR$eg[c("ages", "E", "G")],
               tolerance = 1e-8)
  expect_equal(setC$eg$dE, setR$eg$dE, tolerance = 1e-6)
  expect_equal(setC$survive, setR$survive, tolerance = 1e-9)
  msgR <- WithEngine("R", .Messages(engineTree, setR))
  msgC <- WithEngine("cpp", .Messages(engineTree, setR))
  expect_equal(msgC, msgR, tolerance = 1e-10)
  expect_equal(WithEngine("cpp", .Pieces(engineTree, setR, 7)),
               WithEngine("R", .Pieces(engineTree, setR, 7)), tolerance = 1e-10)
  expect_equal(WithEngine("cpp", .SliceExp(setR, 3, 0.4)),
               WithEngine("R", .SliceExp(setR, 3, 0.4)), tolerance = 1e-10)
  # The slice kernels are the rows, columns and products of that matrix
  M <- WithEngine("R", .SliceExp(setR, 3, 0.4))
  b <- seq_len(nrow(M)) / nrow(M)
  for (engine in c("cpp", "R")) {
    expect_equal(WithEngine(engine, .SliceRow(setR, 3, 0.4, 4)), M[4, ],
                 tolerance = 1e-12)
    expect_equal(WithEngine(engine, .SliceCol(setR, 3, 0.4, 9)), M[, 9],
                 tolerance = 1e-12)
    expect_equal(WithEngine(engine, .SliceMatVec(setR, 3, 0.4, b)),
                 as.vector(M %*% b), tolerance = 1e-12)
    expect_equal(WithEngine(engine, .SliceVecMat(setR, 3, 0.4, b)),
                 as.vector(b %*% M), tolerance = 1e-12)
  }
  expect_error(WithEngine("cpp", .SliceRow(setR, 7, 0.4, 4)), "out of range")
  expect_error(WithEngine("cpp", .SliceCol(setR, 3, 0.4, 0)), "out of range")
  expect_error(WithEngine("cpp", .SliceMatVec(setR, 3, 0.4, b[-1])), "one value per bin")
  # Slice eigendecompositions from the same E grid; eigenvectors are unique up
  # to sign, so compare the matrices they rebuild
  slicesC <- WithEngine("cpp", .AddSlices(engineTree, setR, 6))
  expect_equal(slicesC[c("halfPi", "bounds")], setR[c("halfPi", "bounds")])
  Rebuild <- function(sl) sl$vectors %*% (sl$values * t(sl$vectors))
  for (s in seq_along(setR$slices)) {
    expect_equal(slicesC$slices[[s]][c("eBar", "values")],
                 setR$slices[[s]][c("eBar", "values")], tolerance = 1e-12)
    expect_equal(Rebuild(slicesC$slices[[s]]), Rebuild(setR$slices[[s]]),
                 tolerance = 1e-12)
    expect_equal(abs(slicesC$slices[[s]]$vectors), abs(setR$slices[[s]]$vectors),
                 tolerance = 1e-10)
  }
  # Slices computed in part, then completed, are those computed at once
  for (engine in c("cpp", "R")) {
    full <- WithEngine(engine, .AddSlices(engineTree, setR, 6))
    part <- WithEngine(engine, .AddSlices(engineTree, setR, 6, c(2L, 5L)))
    expect_equal(.MissingSlices(part), c(1L, 3L, 4L, 6L))
    expect_identical(part$slices[c(2, 5)], full$slices[c(2, 5)])
    expect_identical(WithEngine(engine, .CompleteSlices(part)), full)
    expect_identical(WithEngine(engine, .CompleteSlices(full)), full)
    expect_error(WithEngine(engine, .SliceRow(part, 1, 0.4, 4)), "has not been computed")
    expect_error(WithEngine(engine, .Bridge(part, 3, 0.4, 4, 5)), "has not been computed")
  }
  # The slices that a branch overlaps include those of its pieces
  for (v in .PathNodes(engineTree)) {
    expect_true(all(.Pieces(engineTree, setR, v)$slice %in% .BranchSlices(engineTree, 6, v)))
  }
  expect_equal(.BranchSlices(engineTree, 6, .PathNodes(engineTree)), 1:6)
  # A grid at age zero needs no integration
  Q <- setR$Q
  zero <- .EGridCpp(c(0, 0), Q, setR$lambda, setR$mu, setR$psi, 0.3, 1e-10, 1e-14)
  expect_equal(zero$E, matrix(0.7, 2, nrow(Q)))
  expect_equal(zero$G, matrix(0, 2, nrow(Q)))
})

test_that("Parameter moves reuse the frozen model when only `rate` changes", {
  set.seed(4)
  chars <- matrix(sample(0:1, 5 * 3, replace = TRUE), 5)
  priors <- c(TempoPriors()["theta"],
              rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
  Run <- function() {
    set.seed(8)
    TempoMCMC(engineTree, engineModel, enginePar, priors, nIter = 8, nSlice = 4,
              characters = chars, moves = c(tree = 1, joint = 1, nodeAge = 1))
  }
  nCall <- 0
  Precompute <- .Precompute
  local_mocked_bindings(.Precompute = function(...) {
    nCall <<- nCall + 1
    Precompute(...)
  })
  reuse <- Run()
  nReuse <- nCall
  # Recomputing every set from scratch leaves the chain unchanged
  nCall <- 0
  local_mocked_bindings(.SameSet = function(...) FALSE)
  fresh <- Run()
  expect_lt(nReuse, nCall)
  expect_identical(reuse$samples, fresh$samples)
  expect_identical(reuse$acceptance, fresh$acceptance)
})

test_that("Path samplers draw the same paths in both engines", {
  set <- .AddSlices(engineTree, .Precompute(engineTree, enginePar, engineModel), 6)
  msg <- .Messages(engineTree, set)
  Draw <- function(engine, seed, f) {
    set.seed(seed)
    WithEngine(engine, f())
  }
  for (seed in 1:5) {
    drawR <- Draw("R", seed, function() .SampleTree(engineTree, set, msg))
    drawC <- Draw("cpp", seed, function() .SampleTree(engineTree, set, msg))
    expect_identical(drawC$bin, drawR$bin)
    expect_equal(drawC$paths, drawR$paths, tolerance = 1e-9)
    # Densities of the drawn configuration
    nodes <- .PathNodes(engineTree)
    expect_equal(WithEngine("cpp", .LogAugmented(engineTree, set, drawR$paths, drawR$bin)),
                 WithEngine("R", .LogAugmented(engineTree, set, drawR$paths, drawR$bin)),
                 tolerance = 1e-10)
    expect_equal(WithEngine("cpp", .LogWeight(engineTree, set, msg, drawR$paths, nodes)),
                 WithEngine("R", .LogWeight(engineTree, set, msg, drawR$paths, nodes)),
                 tolerance = 1e-10)
    expect_equal(
      WithEngine("cpp", .PathWeight(set, msg$pieces[[4]], drawR$paths[[4]])),
      WithEngine("R", .PathWeight(set, msg$pieces[[4]], drawR$paths[[4]])),
      tolerance = 1e-10)
  }
  # Fixed end bin, and a clade below a branch
  for (engine in c("R", "cpp")) {
    br <- Draw(engine, 9, function() .SampleBranch(set, msg$pieces[[5]], NULL, 4L, 8L))
    expect_equal(br$k[c(1, length(br$k))], c(4, 8))
  }
  expect_equal(Draw("cpp", 9, function() .SampleBranch(set, msg$pieces[[5]], NULL, 4L, 8L)),
               Draw("R", 9, function() .SampleBranch(set, msg$pieces[[5]], NULL, 4L, 8L)),
               tolerance = 1e-9)
  base <- Draw("R", 3, function() .SampleTree(engineTree, set, msg))
  cladeR <- Draw("R", 4, function() {
    .SampleClade(engineTree, set, msg, base$paths, base$bin, 7, base$bin[[6]])
  })
  cladeC <- Draw("cpp", 4, function() {
    .SampleClade(engineTree, set, msg, base$paths, base$bin, 7, base$bin[[6]])
  })
  expect_identical(cladeC$bin, as.integer(cladeR$bin))
  expect_equal(cladeC$paths, cladeR$paths, tolerance = 1e-9)
  expect_error(WithEngine("cpp", .SampleClade(engineTree, set, msg, base$paths,
                                              base$bin, 6, 1L)), "No pieces")
  # A terminal branch: .SampleTip() needs no upward pass, and draws what
  # .SampleClade() draws from the messages
  for (tip in c(1, 2, 5)) {
    kTop <- base$bin[[engineTree$parent[[tip]]]]
    for (engine in c("R", "cpp")) {
      tipDraw <- Draw(engine, 5, function() .SampleTip(engineTree, set, tip, kTop))
      cladeDraw <- Draw(engine, 5, function() {
        .SampleClade(engineTree, set, msg, base$paths, base$bin, tip, kTop)
      })
      expect_equal(tipDraw, cladeDraw$paths[[tip]], tolerance = 1e-12)
      expect_equal(cladeDraw$bin[[tip]], tipDraw$k[[length(tipDraw$k)]])
    }
    expect_equal(Draw("cpp", 5, function() .SampleTip(engineTree, set, tip, kTop)),
                 Draw("R", 5, function() .SampleTip(engineTree, set, tip, kTop)),
                 tolerance = 1e-9)
  }
  # The exact / frozen weight needs the tree and the slice bounds only
  for (engine in c("R", "cpp")) {
    expect_identical(
      WithEngine(engine, .LogWeight(engineTree, set, NULL, base$paths, .PathNodes(engineTree))),
      WithEngine(engine, .LogWeight(engineTree, set, msg, base$paths, .PathNodes(engineTree))))
  }
  # Bridges
  for (ends in list(c(6, 6), c(5, 8))) {
    bR <- Draw("R", 11, function() .Bridge(set, 2, 0.8, ends[1], ends[2]))
    bC <- Draw("cpp", 11, function() .Bridge(set, 2, 0.8, ends[1], ends[2]))
    expect_equal(bC, bR, tolerance = 1e-9)
  }
  # A diagonal slice: eigenvalues equal to the diagonal rates (rate difference
  # exactly 0), and a bridge from bin 5 to bin 6 that jumps once, at the
  # inverse of the truncated exponential
  diagSet <- set
  diagG <- diag(set$Q) + 2 * set$lambda * set$slices[[2]]$eBar - set$sigma
  diagSet$slices[[2]]$values <- diagG
  diagSet$slices[[2]]$vectors <- diag(length(diagG))
  rd <- diagG[[5]] - diagG[[6]]
  for (seed in 1:3) {
    bR <- Draw("R", seed, function() .Bridge(diagSet, 2, 0.8, 5, 6))
    bC <- Draw("cpp", seed, function() .Bridge(diagSet, 2, 0.8, 5, 6))
    expect_equal(bC, bR, tolerance = 1e-9)
    expect_equal(bC$k, c(5, 6))
    set.seed(seed)
    u <- stats::runif(2)[[2]]  # after the draw of the jump target
    expect_equal(bC$t, log1p(u * expm1(rd * 0.8)) / rd, tolerance = 1e-10)
  }
})

test_that("Joint conditioning and infeasible proposals are handled in C++", {
  joint <- engineModel
  joint$joint <- TRUE
  set <- .AddSlices(engineTree, .Precompute(engineTree, enginePar, joint), 4)
  msg <- .Messages(engineTree, set)
  set.seed(2)
  dR <- WithEngine("R", .SampleTree(engineTree, set, msg))
  set.seed(2)
  dC <- WithEngine("cpp", .SampleTree(engineTree, set, msg))
  expect_identical(dC$bin, dR$bin)
  expect_equal(WithEngine("cpp", .LogAugmented(engineTree, set, dR$paths, dR$bin)),
               WithEngine("R", .LogAugmented(engineTree, set, dR$paths, dR$bin)),
               tolerance = 1e-10)
  expect_error(WithEngine("cpp", .Bridge(set, 1, 1e-9, 1, 11)),
               class = "infeasibleProposal")
  tiny <- list(edges = c(1e-9, 0), slice = 1L)
  expect_error(WithEngine("cpp", .SampleBranch(set, tiny, NULL, 1L, 11L)),
               class = "infeasibleProposal")
  bad <- msg
  bad$D[] <- 0
  expect_error(WithEngine("cpp", .SampleTree(engineTree, set, bad)), "No positive",
               class = "infeasibleProposal")
  noBeta <- msg
  noBeta$beta[[7]] <- lapply(noBeta$beta[[7]], function(b) 0 * b)
  expect_error(WithEngine("cpp", .SampleClade(engineTree, set, noBeta, dR$paths,
                                              dR$bin, 7, dR$bin[[6]])),
               class = "infeasibleProposal")
  # Outside the crown conditioning
  fossilSide <- TempoTree(structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
                                         edge.length = c(1, 2, 2, 1),
                                         tip.label = c("a", "b", "c"), Nnode = 2),
                                    class = "phylo"),
                          tipType = c("extant", "extant", "fossil"))
  fs <- .AddSlices(fossilSide, .Precompute(fossilSide, enginePar, engineModel), 4)
  d <- .SampleTree(fossilSide, fs, .Messages(fossilSide, fs))
  expect_equal(WithEngine("cpp", .LogAugmented(fossilSide, fs, d$paths, d$bin)), -Inf)
})

test_that("The C++ kernels reject arguments that do not fit the model", {
  set <- .AddSlices(engineTree, .Precompute(engineTree, enginePar, engineModel), 4)
  msg <- .Messages(engineTree, set)
  pc <- .Pieces(engineTree, set, 7)
  K <- nrow(set$Q)
  Cpp <- function(expr) WithEngine("cpp", expr)
  expect_error(Cpp(.Pieces(engineTree, set, 99)), "out of range")
  expect_error(Cpp(.SampleTip(engineTree, set, 99, 1L)), "out of range")
  expect_error(Cpp(.SampleTip(engineTree, set, 1, K + 1L)), "out of range")
  expect_error(Cpp(.SampleBranch(set, pc, NULL, 1L, K + 1L)), "out of range")
  expect_error(Cpp(.SampleBranch(set, list(edges = pc$edges, slice = c(pc$slice, 1L)),
                                 NULL, 1L, 2L)), "one more edge")
  expect_error(Cpp(.SampleBranch(set, list(edges = pc$edges, slice = pc$slice + 99L),
                                 NULL, 1L, 2L)), "out of range")
  expect_error(Cpp(.SampleBranch(set, pc, list(1, 2), 1L)), "one value per bin")
  expect_error(Cpp(.SampleBranch(set, pc, list(numeric(K)), 1L)), "do not match the pieces")
  short <- msg
  short$D <- short$D[, -1]
  expect_error(Cpp(.SampleTree(engineTree, set, short)), "do not match the tree")
  expect_error(Cpp(.LogWeight(engineTree, set, NULL, list(), 99L)), "out of range")
  expect_error(.SliceExpCpp(set, 99L, 0.1), "out of range")
  wrong <- set
  wrong$slices[[1]]$vectors <- wrong$slices[[1]]$vectors[-1, ]
  expect_error(Cpp(.SliceRow(wrong, 1, 0.1, 1)), "does not match the model")
  off <- rep(1, K - 1)
  expect_error(.SlicesCpp(set, 0.5, off[-1], 1L), "adjacent bins")
  expect_error(.SlicesCpp(set, 0.5, off, 5L), "out of range")
  # A generator that is not finite has no eigenpairs: its kernels are NaN
  nonFinite <- .SlicesCpp(set, 0.5, off * NaN, 1L)[[1]]
  expect_true(all(is.na(nonFinite$values)) && all(is.na(nonFinite$vectors)))
  expect_equal(nonFinite$eBar, .EVector(set$eg, 0.5), tolerance = 1e-12)
})

test_that("Character likelihoods agree between engines", {
  set.seed(3)
  chars <- matrix(sample(0:2, 5 * 6, replace = TRUE), 5)
  chars[2, 3] <- NA
  lengths <- runif(9, 0, 0.6)
  lengths[3] <- 0
  expect_equal(MkLikelihood(engineTree, chars, lengths, 3, engine = "cpp"),
               MkLikelihood(engineTree, chars, lengths, 3, engine = "R"),
               tolerance = 1e-12)
  expect_equal(MkLikelihood(engineTree, chars[, 0, drop = FALSE], lengths, 3,
                            engine = "cpp"), 0)
  expect_error(MkLikelihood(engineTree, chars, lengths, 2, engine = "cpp"),
               "n_states")
  set <- .AddSlices(engineTree, .Precompute(engineTree, enginePar, engineModel), 4)
  d <- .SampleTree(engineTree, set, .Messages(engineTree, set))
  x <- set$grid$x
  expect_equal(WithEngine("cpp", .CharacterLengths(engineTree, x, d$paths, 0.4, 0.7)),
               WithEngine("R", .CharacterLengths(engineTree, x, d$paths, 0.4, 0.7)),
               tolerance = 1e-12)
})

test_that("Chains match between engines", {
  set.seed(4)
  chars <- matrix(sample(0:1, 5 * 3, replace = TRUE), 5)
  priors <- c(TempoPriors()[c("lambda", "theta")],
              rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
  model <- engineModel
  Run <- function(engine) {
    set.seed(5)
    TempoMCMC(engineTree, model, enginePar, priors, nIter = 6, burnin = 0,
              nSlice = 4, characters = chars,
              moves = c(tree = 1, node = 1, tip = 1, branch = 1, joint = 1,
                        nodeAge = 1, slide = 1), engine = engine)
  }
  cpp <- Run("cpp")
  ref <- Run("R")
  expect_equal(cpp$samples, ref$samples, tolerance = 1e-7)
  expect_equal(cpp$acceptance, ref$acceptance)
  set.seed(6)
  mC <- MarginalMCMC(engineTree, model, enginePar, priors["lambda"], nIter = 3,
                     engine = "cpp")
  set.seed(6)
  mR <- MarginalMCMC(engineTree, model, enginePar, priors["lambda"], nIter = 3,
                     engine = "R")
  expect_equal(mC, mR, tolerance = 1e-8)
  set.seed(7)
  pC <- SampleTempoPaths(engineTree, enginePar, model, n = 4, nSlice = 4, engine = "cpp")
  set.seed(7)
  pR <- SampleTempoPaths(engineTree, enginePar, model, n = 4, nSlice = 4, engine = "R")
  expect_equal(pC[c("occupancy", "branchX", "meanX")], pR[c("occupancy", "branchX", "meanX")],
               tolerance = 1e-8)
  # Weights near zero: compare on the absolute scale
  expect_lt(max(abs(pC$logWeight - pR$logWeight)), 1e-8)
  expect_equal(pC$logLik, pR$logLik, tolerance = 1e-9)
})

test_that("Tree-move kernels agree between engines", {
  tree <- engineRanged
  set <- .AddSlices(tree, .Precompute(tree, enginePar, engineModel), 6)
  set.seed(2)
  d <- .SampleTree(tree, set, .Messages(tree, set))
  Agree <- function(f) {
    expect_equal(WithEngine("cpp", f()), WithEngine("R", f()), tolerance = 1e-10)
  }
  pc <- .Pieces(tree, set, 7)
  expect_named(pc, c("edges", "slice"))
  Agree(function() .LogTransferRow(set, pc, 3))
  Agree(function() .LogTransferCol(set, pc, 5))
  Agree(function() .TransferRow(set, pc, 3))
  Agree(function() .TransferCol(set, pc, 5))
  Agree(function() .LogTransferVec(set, pc, set$psi * seq_along(set$halfPi)))
  # R's max() is NaN if any element is: a finite maximum would differ here.
  # One NaN in halfPi leaves one element of a row or a column NaN.
  bad <- set
  bad$halfPi[[2]] <- NaN
  expect_equal(sum(is.nan(WithEngine("cpp", .SliceRow(bad, pc$slice[[1]], 0.3, 1)))), 1)
  expect_true(all(is.nan(WithEngine("cpp", .LogTransferRow(bad, pc, 1)))))
  Agree(function() .LogTransferRow(bad, pc, 1))
  Agree(function() .LogTransferCol(bad, pc, 3))
  expect_error(WithEngine("cpp", .LogTransferRow(set, pc, 12L)), "out of range")
  Agree(function() .LogPathExact(tree, set, 7, d$paths[[7]]))
  Agree(function() .TipLogWeights(tree, set, 1, 4L))
  Agree(function() .LogTipQ(tree, set, 4, d$paths[[4]]))
  Agree(function() .LogBridges(tree, set, .PathNodes(tree), d$paths))
  # Bin of node 7 with its fossil tip marginalized, or with both ends fixed
  Agree(function() {
    .NodeLogWeights(tree, set, 7, set$lambda, d$bin[[6]], c(1, 8), c(NA, d$bin[[8]]))
  })
  Agree(function() .NodeLogWeights(tree, set, 8, set$psi, d$bin[[7]], 2, d$bin[[2]]))

  # Draws: same bins and paths, and the same random numbers consumed, also
  # when a draw is infeasible
  Draw <- function(engine, f) {
    set.seed(9)
    out <- tryCatch(WithEngine(engine, f()),
                    infeasibleProposal = function(e) "infeasible")
    list(out = out, after = stats::runif(1))
  }
  Both <- function(f) {
    cpp <- Draw("cpp", f)
    ref <- Draw("R", f)
    expect_equal(cpp, ref, tolerance = 1e-9)
    cpp$out
  }
  drawn <- Both(function() .DrawBridges(tree, set, c(7, 1, 8), d$bin, d$paths))
  expect_equal(drawn$paths[-c(1, 7, 8)], d$paths[-c(1, 7, 8)])
  expect_length(Both(function() .DrawBridges(tree, set, c(7, 1), d$bin, list()))$paths, 7)
  tip <- Both(function() .DrawTip(tree, set, 1, 4L))
  expect_equal(tip$path$k[[length(tip$path$k)]], tip$bin)

  # Infeasible: branch 1 draws, then branch 7 crosses a slice whose transfer
  # matrix is zero; a fossil tip with no sampling weight
  poisoned <- set
  poisoned$slices[[6]]$values[] <- -Inf
  expect_identical(
    Both(function() .DrawBridges(tree, poisoned, c(1, 7), d$bin, d$paths)),
    "infeasible"
  )
  noTip <- set
  noTip$psi <- 0 * set$psi
  expect_identical(Both(function() .DrawTip(tree, noTip, 1, 4L)), "infeasible")

  # Rebuild after tips swap clades, a fossil becomes a sampled ancestor, and a
  # regraft that changes the postorder
  swap <- tree
  swap$parent[c(1, 4)] <- c(9, 7)
  swap$age[7] <- 3.5
  ancestor <- tree
  ancestor$tipType[4] <- "ancestor"
  ancestor$age[9] <- ancestor$age[4]
  regraft <- tree
  regraft$parent[c(4, 8)] <- c(7, 9)
  for (tr in list(tree, swap, ancestor, regraft)) {
    expect_identical(WithEngine("cpp", .Rebuild(tr)), WithEngine("R", .Rebuild(tr)))
  }
  expect_true(.Rebuild(ancestor)$sampled[[4]])
  expect_equal(.Rebuild(regraft)$postorder, c(8, 9, 7, 6))
})

test_that("Chains with every tree move match between engines", {
  set.seed(8)
  chars <- matrix(sample(0:1, 5 * 3, replace = TRUE), 5)
  priors <- c(TempoPriors()["lambda"],
              rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
  Run <- function(engine) {
    set.seed(10)
    TempoMCMC(engineRanged, engineModel, enginePar, priors,
              nIter = 12, burnin = 0, nSlice = 4, characters = chars,
              moves = c(tree = 1, nodeAge = 2, fossilAge = 2, slide = 2, fnpr = 2, saJump = 2),
              engine = engine)
  }
  cpp <- Run("cpp")
  ref <- Run("R")
  expect_equal(cpp$samples, ref$samples, tolerance = 1e-7)
  expect_equal(cpp$acceptance, ref$acceptance)
  expect_true(all(cpp$acceptance[c("nodeAge", "fossilAge", "slide", "fnpr", "saJump")] > 0))
})

test_that("Chains with shift moves and fractional counts match between engines", {
  set.seed(12)
  chars <- matrix(sample(0:1, 5 * 4, replace = TRUE), 5)
  priors <- c(TempoPriors()[c("lambda", "mu", "theta")],
              rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
  Run <- function(engine) {
    set.seed(13)
    TempoMCMC(engineRanged, engineModel, enginePar, priors,
              nIter = 10, burnin = 4, nSlice = 4, characters = chars,
              moves = c(TempoMoves(engineRanged, chars, local = 0.6), joint = 0.5,
                        nodeAge = 1),
              engine = engine)
  }
  cpp <- Run("cpp")
  ref <- Run("R")
  expect_equal(cpp$samples, ref$samples, tolerance = 1e-7)
  expect_equal(cpp$acceptance, ref$acceptance)
  expect_equal(cpp$moves, ref$moves)
  expect_gt(cpp$acceptance[["shift"]], 0)
})

# #136: the R pruner returns -Inf when the prior-weighted root sum is zero
test_that("A zero prior gives -Inf in the R pruner, joint or not (#136)", {
  K <- 5
  Q <- matrix(1, K, K)
  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  for (joint in c(TRUE, FALSE)) {
    expect_identical(WithEngine("R", .PruneTree(engineTree, Q, 0.5, 0.2, 0.1, 0.6,
                                                0, rep(0, K), "none", joint,
                                                "root")), -Inf)
  }
})
