Phylo <- function(edge, len, labels = paste0("t", seq_len(nrow(edge) / 2 + 1)),
                  nNode = length(labels) - 1L) {
  structure(list(edge = edge, edge.length = len, tip.label = labels,
                 Nnode = nNode), class = "phylo")
}
# ((a:2,(b:1.5,f:0):1.5):1,(c:1.2,d:3.3):0.7); a, c fossils; f sampled ancestor
saTree <- Phylo(rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                      c(9, 4), c(9, 5)),
                c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3), c("a", "b", "f", "c", "d"))

test_that("TempoTree() reads ages and tip types", {
  tt <- TempoTree(saTree)
  expect_s3_class(tt, "TempoTree")
  expect_identical(TempoTree(tt), tt)
  expect_equal(tt$tipType, c("fossil", "extant", "ancestor", "fossil", "extant"))
  expect_equal(tt$age, c(1, 0, 1.5, 2.1, 0, 4, 3, 1.5, 3.3))
  expect_equal(tt$sampled, c(FALSE, FALSE, TRUE, FALSE))
  expect_equal(tt$root, 6L)
  expect_true(all(match(tt$parent[tt$postorder][-length(tt$postorder)],
                        tt$postorder) > seq_len(length(tt$postorder) - 1)))
  expect_equal(tt$stem, 0)
  rooted <- saTree
  rooted$root.edge <- 0.5
  expect_equal(TempoTree(rooted)$stem, 0.5)

  # Ages and types from attributes, as set by ReconstructedTree()
  attributed <- structure(saTree, nodeTime = 4 - tt$age,
                          tipType = c("extinct", "extant", "ancestor", "fossil",
                                      "extant"))
  expect_equal(TempoTree(attributed, present = 4)$age, tt$age)
  expect_equal(TempoTree(attributed)$tipType[1], "fossil")
  expect_equal(TempoTree(saTree, ages = tt$age + 1e-10)$age, tt$age, tolerance = 1e-9)
})

test_that("TempoTree() validates input", {
  expect_error(TempoTree(list()), "phylo")
  expect_error(TempoTree(Phylo(rbind(c(4, 1), c(4, 2), c(4, 3)), c(1, 1, 1),
                               c("a", "b", "c"), nNode = 1)), "binary")
  expect_error(TempoTree(saTree, ages = rev(TempoTree(saTree)$age)), "decrease")
  expect_error(TempoTree(saTree, tipType = rep("tip", 5)), "tipType")
  expect_error(TempoTree(saTree, tipType = rep("extant", 5)), "age zero")
  twoSA <- Phylo(rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)), c(1, 0, 0, 2))
  expect_error(TempoTree(twoSA, tipType = c("ancestor", "ancestor", "extant")),
               "two sampled")
})

test_that("DCETModel() validates and stores settings", {
  m <- DCETModel(nBin = 11, rootPrior = "unif", condition = "none")
  expect_s3_class(m, "DCETModel")
  expect_equal(m$rootPrior, "uniform")
  expect_equal(DCETModel(nBin = 3, rootPrior = c(1, 2, 1))$rootPrior, c(1, 2, 1))
  expect_error(DCETModel(nBin = 3, rootPrior = c(1, 2)), "one non-negative")
  expect_error(DCETModel(rootPrior = "flat"))
})

test_that("Start-bin priors", {
  par <- list(lambda = 0.6, mu = 0.2, theta = 0.3, s = 1)
  for (prior in list("equilibrium", "stationary", "uniform", 1:11)) {
    set <- .Setup(par, DCETModel(nBin = 11, zRange = c(-2, 2), rootPrior = prior))
    expect_equal(sum(set$prior), 1)
  }
  expect_equal(.Setup(par, DCETModel(nBin = 11, zRange = c(-2, 2),
                                     rootPrior = 1:11))$prior, (1:11) / 66)
  eq <- .Setup(par, DCETModel(nBin = 11, zRange = c(-2, 2)))
  expect_equal(eq$prior, TempoEquilibrium(eq$Q, eq$lambda, eq$mu)$p)
})

test_that("beta = 0 collapses to the analytic FBD likelihood for any Q", {
  rooted <- saTree
  rooted$root.edge <- 0.8
  tt <- TempoTree(rooted)
  set.seed(1)
  for (condition in c("none", "extant", "survival")) {
    for (removal in c(0, 0.4)) {
      for (start in c("root", "origin")) {
        nBin <- 6
        Q <- matrix(runif(nBin * nBin), nBin)
        diag(Q) <- 0
        diag(Q) <- -rowSums(Q)
        prior <- runif(nBin)
        expect_equal(
          .PruneTree(tt, Q, 0.5, 0.2, 0.1, 0.6, removal, prior / sum(prior),
                     condition, FALSE, start),
          FBDTreeLikelihood(tt, 0.5, 0.2, 0.1, 0.6, removal, condition, start),
          tolerance = 1e-8
        )
      }
    }
  }
  # Through the public interface, on a tempo generator
  par <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.4, s = 1.3)
  model <- DCETModel(nBin = 11, zRange = c(-2, 2), beta = 0, rho = 0.6)
  expect_equal(TreeLikelihood(saTree, par, model),
               FBDTreeLikelihood(saTree, 0.5, 0.2, 0.1, 0.6), tolerance = 1e-8)
  # Extant-only, no fossil sampling
  extant <- Phylo(rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)), c(1, 2, 2, 3))
  par$psi <- NULL
  expect_equal(TreeLikelihood(extant, par, model),
               FBDTreeLikelihood(extant, 0.5, 0.2, 0, 0.6), tolerance = 1e-8)
})

test_that("Joint and marginal conditioning coincide when tempo is irrelevant", {
  par <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.4, s = 1)
  joint <- DCETModel(nBin = 11, zRange = c(-2, 2), beta = 0, joint = TRUE)
  marginal <- DCETModel(nBin = 11, zRange = c(-2, 2), beta = 0)
  expect_equal(TreeLikelihood(saTree, par, joint),
               TreeLikelihood(saTree, par, marginal), tolerance = 1e-8)
  # but not otherwise
  joint$beta <- marginal$beta <- 1
  expect_gt(abs(TreeLikelihood(saTree, par, joint) -
                  TreeLikelihood(saTree, par, marginal)), 1e-3)
})

test_that("Tempo-dependent likelihood is finite and responds to beta", {
  par <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.4, s = 1)
  rooted <- saTree
  rooted$root.edge <- 0.8
  m1 <- DCETModel(nBin = 11, zRange = c(-2, 2), start = "origin")
  ll1 <- TreeLikelihood(rooted, par, m1)
  expect_true(is.finite(ll1))
  m0 <- m1
  m0$beta <- 0
  expect_gt(abs(ll1 - TreeLikelihood(rooted, par, m0)), 1e-3)
  # Survival conditioning with removal
  m1$removal <- 0.3
  m1$condition <- "survival"
  expect_true(is.finite(TreeLikelihood(rooted, par, m1)))
})

test_that("TreeLikelihood() rejects impossible settings", {
  par <- list(lambda = 0.5, mu = 0.2, theta = 0.4, s = 1)
  model <- DCETModel(nBin = 11, zRange = c(-2, 2))
  expect_error(TreeLikelihood(saTree, par, model), "psi > 0")
  par$psi <- 0.1
  expect_error(TreeLikelihood(saTree, par, DCETModel(nBin = 11, zRange = c(-2, 2),
                                                    start = "origin")),
               "root edge")
  rootSA <- Phylo(rbind(c(4, 1), c(4, 5), c(5, 2), c(5, 3)), c(0, 1, 2, 2))
  expect_error(TreeLikelihood(rootSA, par, model), "root cannot")
  rootSA$root.edge <- 1
  model$start <- "origin"
  expect_true(is.finite(TreeLikelihood(rootSA, par, model)))
  model$rho <- 0
  model$condition <- "none"
  expect_equal(TreeLikelihood(rootSA, par, model), -Inf)
})

test_that("FBDTreeLikelihood() matches quadrature of the D equation", {
  # Two extant tips: D = rho * exp(int g); root carries no lambda
  lambda <- 0.7
  mu <- 0.3
  rho <- 0.5
  g <- function(t) -(lambda + mu) + 2 * lambda * FBDExtinction(t, lambda, mu, 0, rho)
  cherry <- Phylo(rbind(c(3, 1), c(3, 2)), c(2, 2))
  expect_equal(FBDTreeLikelihood(cherry, lambda, mu, rho = rho, condition = "none"),
               2 * (log(rho) + integrate(g, 0, 2, rel.tol = 1e-12)$value),
               tolerance = 1e-9)
})

test_that("Trees incompatible with crown conditioning have zero likelihood", {
  # Root daughters: (a, b) with an extant tip, and a lone fossil c
  fossilSide <- Phylo(rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)), c(1, 2, 2, 1),
                      c("a", "b", "c"))
  tt <- TempoTree(fossilSide, tipType = c("extant", "extant", "fossil"))
  par <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.4, s = 1)
  model <- DCETModel(nBin = 11, zRange = c(-2, 2))
  expect_equal(TreeLikelihood(tt, par, model), -Inf)
  expect_equal(FBDTreeLikelihood(tt, 0.5, 0.2, 0.1), -Inf)
  model$condition <- "survival"
  expect_true(is.finite(TreeLikelihood(tt, par, model)))
  expect_true(.Compatible(tt, "survival"))
  # With an origin, at least one extant tip is needed
  fossilsOnly <- TempoTree(fossilSide, ages = c(1, 1, 2, 3, 2),
                           tipType = rep("fossil", 3))
  expect_false(.Compatible(fossilsOnly, "extant", origin = TRUE))
  expect_true(.Compatible(tt, "extant", origin = TRUE))
})

test_that("D keeps relative accuracy on long decaying branches (#90)", {
  # Two fossils on ~300-unit branches: D decays by ~e^-60, far below atol.
  # Before #90 both engines were 65-68 nats too high here at default
  # tolerances (data-raw/issue90-results/)
  long <- TempoTree(Phylo(rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
                          c(10, 300, 290, 310), c("a", "b", "c")),
                    tipType = c("fossil", "fossil", "extant"))
  long$stem <- 20
  par <- list(lambda = 0.2, mu = 0.15, psi = 0.05, theta = 0.1, s = 0.5)
  model <- DCETModel(nBin = 11, zRange = c(-3, 3), beta = 0, rho = 0.5,
                     condition = "survival", start = "origin")
  fbd <- FBDTreeLikelihood(long, 0.2, 0.15, 0.05, 0.5, condition = "survival",
                           start = "origin")
  cpp <- TreeLikelihood(long, par, model, engine = "cpp")
  r <- TreeLikelihood(long, par, model, engine = "R")
  expect_lt(abs(cpp - fbd), 1e-6)
  expect_lt(abs(r - fbd), 1e-6)
  expect_equal(cpp, r, tolerance = 1e-8)
  # Tempo-dependent: against the tight-tolerance value
  model$beta <- 1
  tight <- TreeLikelihood(long, par, model, atol = 1e-40, engine = "cpp")
  cpp <- TreeLikelihood(long, par, model, engine = "cpp")
  r <- TreeLikelihood(long, par, model, engine = "R")
  expect_lt(abs(cpp - tight), 1e-6)
  expect_lt(abs(r - tight), 1e-6)
  expect_equal(cpp, r, tolerance = 1e-8)
  # The branch solution: D, renormalised within the branch, and its log scale
  D0 <- c(0.2, 1, 0.5)
  Q <- matrix(c(-1, 1, 0, 0.5, -1, 0.5, 0, 1, -1), 3, byrow = TRUE)
  Branch <- function(atol) {
    d <- .BranchODE(D0 * 3, rep(0.4, 3), 200, Q, c(0.2, 0.3, 0.4), 0.15,
                    c(0.4, 0.5, 0.6), 1e-10, atol)
    log(as.vector(d)) + attr(d, "logScale")
  }
  branch <- Branch(1e-14)
  expect_lt(max(branch), -30)
  expect_equal(branch, Branch(1e-60), tolerance = 1e-8)
  expect_equal(attr(.BranchODE(D0, rep(0.4, 3), 0, Q, 0.2, 0.15, 0.4, 1e-10,
                               1e-14), "logScale"), 0)
})

test_that("FBDTreeLikelihood() handles rho = 0 (#90)", {
  # All-fossil tree, sampling window ending before the present
  fossils <- TempoTree(Phylo(rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
                             c(1, 2, 2.5, 3), c("a", "b", "c")),
                       ages = c(1.5, 1, 0.5, 4.5, 3.5),
                       tipType = rep("fossil", 3))
  fossils$stem <- 1
  par <- list(lambda = 0.5, mu = 0.3, psi = 0.2, theta = 0.4, s = 1)
  model <- DCETModel(nBin = 11, zRange = c(-2, 2), beta = 0, rho = 0,
                     condition = "survival", start = "origin")
  fbd <- FBDTreeLikelihood(fossils, 0.5, 0.3, 0.2, rho = 0,
                           condition = "survival", start = "origin")
  expect_true(is.finite(fbd))
  expect_equal(TreeLikelihood(fossils, par, model, engine = "cpp"), fbd,
               tolerance = 1e-8)
  expect_equal(TreeLikelihood(fossils, par, model, engine = "R"), fbd,
               tolerance = 1e-8)
  # An extant tip cannot be sampled with rho = 0
  extant <- TempoTree(Phylo(rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
                            c(1, 2, 2, 3), c("a", "b", "c")),
                      tipType = c("fossil", "extant", "extant"))
  for (condition in c("none", "survival", "extant")) {
    expect_equal(FBDTreeLikelihood(extant, 0.5, 0.3, 0.2, rho = 0,
                                   condition = condition), -Inf)
  }
})

test_that("Engines agree when D dips below the floor and recovers (#164)", {
  # D starts in bin 1, which decays at ~50 per unit time, and leaks at 1e-10
  # into bin 2, where E ~ 1 - rho is close to 1, so 2 lambda E > sigma and D
  # grows.  max D dips to ~1e-12, near atol, then recovers above the floor
  # (atol / rtol = 1e-4) by the end of the branch.  Before #164 the R engine,
  # which re-solved only branches whose D ended below the floor, was ~5e-3
  # nats out here; the C++ engine rescales D at every step
  tree <- TempoTree(Phylo(rbind(c(3, 1), c(3, 2)), c(20, 20), c("a", "b")))
  Q <- matrix(c(-1e-10, 1e-10, 1e-10, -1e-10), 2, byrow = TRUE)
  mask <- matrix(c(1, 0), 2, 2, byrow = TRUE)
  Lik <- function(engine, rtol = 1e-10, atol = 1e-14) {
    withr::with_options(list(EvoTempo.engine = engine), .PruneTree(
      tree, Q, c(1, 1), c(50, 0), c(0, 0), 1e-10, 0, c(0.5, 0.5), "none",
      FALSE, "root", rtol, atol, tipMask = mask
    ))
  }
  tight <- Lik("cpp", 1e-13, 1e-40)
  cpp <- Lik("cpp")
  r <- Lik("R")
  # Both engines are ~1e-6 from tight (whose own rtol 1e-12 and 1e-13 values
  # differ by 1e-6: E near 1 is ill-conditioned here); 1e-4 leaves margins of
  # ~100 against that and ~50 against the error before #164
  expect_lt(abs(cpp - tight), 1e-4)
  expect_lt(abs(r - tight), 1e-4)
  expect_lt(abs(r - cpp), 1e-4)
})

test_that("A failed branch solve in the C++ engine is an error (#64)", {
  # A non-finite D entry in a later bin keeps the branch's scale finite, so
  # the E solve succeeds and only the ED solve fails
  tree <- TempoTree(Phylo(rbind(c(3, 1), c(3, 2)), c(1, 1), c("a", "b")))
  Q <- matrix(c(-1, 1, 1, -1), 2, byrow = TRUE)
  withr::local_options(EvoTempo.engine = "cpp")
  Lik <- function(mask) {
    .PruneTree(tree, Q, c(1, 1), c(0.5, 0.5), c(0, 0), 0.5, 0, c(0.5, 0.5),
               "none", FALSE, "root", tipMask = mask)
  }
  expect_true(is.finite(Lik(matrix(1, 2, 2))))
  expect_error(Lik(matrix(c(1, NaN), 2, 2, byrow = TRUE)), "ODE solver failed")
})
