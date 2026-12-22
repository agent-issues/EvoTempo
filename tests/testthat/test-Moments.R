coreGrid <- function(nBin = 161, zMax = 8) TempoGrid(nBin, c(-zMax, zMax), location = "bm")

test_that("Diversity moments match the constant-rate birth-death process", {
  Q <- TempoGenerator(TempoGrid(11, c(-2, 2), location = "bm"), 0.1)
  t <- c(0, 10, 100)
  lambda <- 0.6
  mu <- 0.4
  r <- lambda - mu
  mom <- DiversityMoments(t, Q, lambda, mu, second = TRUE)
  expect_equal(mom$mean, matrix(exp(r * t), 3, 11), tolerance = 1e-9)
  m2 <- 2 * lambda / r * exp(2 * r * t) + (1 - 2 * lambda / r) * exp(r * t)
  expect_equal(mom$meanSquare, matrix(m2, 3, 11), tolerance = 1e-7)
  expect_named(DiversityMoments(t, Q, lambda, mu), "mean")
})

test_that("Equilibrium growth is the Perron eigenvalue and the log-slope", {
  grid <- coreGrid()
  Q <- TempoGenerator(grid, 0.01)
  rates <- BinRates(grid, 0.51, 0.5)
  eq <- TempoEquilibrium(Q, rates$lambda, rates$mu)
  expect_equal(eq$growth, sum((rates$lambda - rates$mu) * eq$p))
  expect_equal(eq$growth, 0.014332, tolerance = 1e-4)
  n <- DiversityMoments(c(400, 500), Q, rates$lambda, rates$mu)$mean[, 81]
  expect_lt(abs(diff(log(n)) / 100 - eq$growth), 1e-6)
  # Equilibrium is stationary under the normalized replicator dynamics
  p <- TempoDistribution(50, Q, rates$lambda, rates$mu, start = eq$p)
  expect_equal(as.vector(p), eq$p, tolerance = 1e-7)
})

test_that("Equilibrium mean is 0 when r = theta (corrected A.28)", {
  grid <- coreGrid()
  for (scheme in c("central", "upwind")) {
    Q <- TempoGenerator(grid, 0.01, scheme = scheme)
    p <- TempoEquilibrium(Q, 0.51 * exp(grid$x), 0.5 * exp(grid$x))$p
    expect_equal(sum(p * grid$x), 0, tolerance = 1e-10)
  }
  # Corrected A.28 at r != theta: (r - theta)<x e^x> - r <x><e^x> = 0
  Q <- TempoGenerator(grid, 0.01)
  r <- 0.02
  p <- TempoEquilibrium(Q, r * exp(grid$x))$p
  ex <- exp(grid$x)
  expect_equal((r - 0.01) * sum(p * grid$x * ex) -
                 r * sum(p * grid$x) * sum(p * ex), 0, tolerance = 1e-10)
  expect_equal(sum(p * grid$x), 0.634, tolerance = 1e-3)
})

test_that("Equilibrium mean is -alpha s^2 when r = 0 (A.26)", {
  for (s in c(0.5, 1, 2)) {
    grid <- TempoGrid(201, c(-10, 10), s = s, location = "bm")
    Q <- TempoGenerator(grid, 0.01, scheme = "sqra")
    p <- TempoEquilibrium(Q)$p
    expect_equal(sum(p * grid$x), -s^2, tolerance = 1e-8)
  }
  grid <- TempoGrid(161, c(-8, 8), location = "bm")
  p <- TempoEquilibrium(TempoGenerator(grid, 0.01, alpha = 0.5,
                                       scheme = "sqra"))$p
  expect_equal(sum(p * grid$x), -0.5, tolerance = 1e-8)
})

test_that("TempoEquilibrium() handles non-generator rate matrices", {
  bm <- BuddMannGenerator()
  r <- 0.01 * exp(bm$x)
  eq <- TempoEquilibrium(bm$Q, r)
  expect_true(all(eq$p > 0))
  expect_equal(eq$growth, sum(r * eq$p), tolerance = 1e-8)
  # Tridiagonal with positive off-diagonals, but rows that do not sum to zero
  Q <- TempoGenerator(TempoGrid(8, c(-2, 2)), 0.3)
  r <- seq(-0.2, 0.3, length.out = 8)
  loss <- c(0.1, 0, 0.3, 0, 0, 0.2, 0, 0.4)
  expect_equal(TempoEquilibrium(Q - diag(loss), r), TempoEquilibrium(Q, r - loss),
               tolerance = 1e-12)
})

# Budd & Mann's location at large s: Q's entries reach 1e16 and 5e18 (#59)
StiffEquilibrium <- function(s) {
  grid <- TempoGrid(16, c(-3, 3), s, location = "bm")
  rates <- BinRates(grid, 0.47, 0.136)
  TempoEquilibrium(TempoGenerator(grid, 0.306), rates$lambda, rates$mu)
}

test_that("Equilibrium is accurate when Q's entries dwarf the growth rate", {
  # Quadruple-precision values (__float128 bisection, issue #59)
  reference <- list(
    "12" = list(growth = 54.394598617132537, p = c(
      1.312697802632325e-63, 2.759724244026698e-48, 4.092666123298508e-35,
      4.370604256523428e-24, 3.414370272202008e-15, 1.975644256892582e-08,
      8.552652913763505e-04, 2.793260967477164e-01, 6.970227104625804e-01,
      2.254627582995213e-02, 2.477629855951923e-04, 1.858223399400439e-06,
      1.065453917836266e-08, 4.822182588057867e-11, 1.727396994776239e-13,
      4.787353269987409e-16
    )),
    "14" = list(growth = 87.76955229957656, p = c(
      1.359565543377606e-73, 8.360273639264572e-56, 1.629464665684318e-40,
      1.027610082246838e-27, 2.130149795393158e-17, 1.469553304680210e-09,
      3.408150568515556e-04, 2.679281917632938e-01, 7.206960122337862e-01,
      1.098056596150130e-02, 5.423028855214167e-05, 1.827546666221462e-07,
      4.708359776078056e-10, 9.575093757936991e-13, 1.541189206483230e-15,
      1.919215267734610e-18
    ))
  )
  for (s in names(reference)) {
    eq <- StiffEquilibrium(as.numeric(s))
    expected <- reference[[s]]
    # Relative error of every bin, not the mean over bins
    expect_lt(max(abs(eq$p / expected$p - 1)), 1e-11)
    expect_equal(eq$growth, expected$growth, tolerance = 1e-13)
  }
})

test_that("Equilibrium agrees with a dense eigensolver at moderate rates", {
  for (location in c("mean", "bm")) {
    for (rates in list(c(0.2, 0.15), c(0.15, 0.2), c(0.05, 0))) {
      grid <- TempoGrid(26, c(-5, 5), 0.8, location = location)
      Q <- TempoGenerator(grid, 0.05)
      bin <- BinRates(grid, rates[[1]], rates[[2]])
      eq <- TempoEquilibrium(Q, bin$lambda, bin$mu)
      eig <- eigen(t(Q) + diag(bin$lambda - bin$mu))
      lead <- which.max(Re(eig$values))
      p <- abs(Re(eig$vectors[, lead]))
      expect_equal(eq$growth, Re(eig$values[[lead]]), tolerance = 1e-9)
      expect_equal(eq$p, p / sum(p), tolerance = 1e-9)
      # Each bin's own balance, relative to its share: rare bins count too
      flow <- as.vector(eq$p %*% (Q - diag(diag(Q))))
      loss <- eq$growth - (bin$lambda - bin$mu) - diag(Q)
      expect_lt(max(abs(flow / (loss * eq$p) - 1)), 1e-10)
    }
  }
})

test_that("Equilibrium resolves rates below the last digit of the net rates", {
  # Where s is large and mu > lambda, the slowest bin holds nearly all species
  # and leaves at a rate that vanishes beside its net rate
  grid <- TempoGrid(26, c(-5, 5), 7)
  bin <- BinRates(grid, 0.136, 0.47, beta = 0.25)
  Q <- TempoGenerator(grid, 0.05)
  eq <- TempoEquilibrium(Q, bin$lambda, bin$mu)
  # Noda iteration in 700-digit arithmetic
  expect_equal(eq$growth, -1.157753355829096e-07, tolerance = 1e-13)
  expected <- c(1, 4.0711326205793597e-19, 8.3484120732566268e-37, 1.1079649834899696e-53)
  expect_lt(max(abs(eq$p[1:4] / expected - 1)), 1e-11)
  # The same with the bins in reverse order
  mirror <- TempoEquilibrium(Q[26:1, 26:1], rev(bin$lambda), rev(bin$mu))
  expect_lt(max(abs(mirror$p[26:23] / expected - 1)), 1e-11)

  # Equal net rates leave the stationary law, here a discretized Gaussian
  grid <- TempoGrid(26, c(-5, 5), 5)
  bin <- BinRates(grid, 0.47, 0.136, beta = 0)
  Q <- TempoGenerator(grid, 0.05)
  gaussian <- dnorm(grid$z) / sum(dnorm(grid$z))
  expect_equal(TempoEquilibrium(Q, bin$lambda, bin$mu)$p, gaussian, tolerance = 1e-13)
  # Almost equal net rates: the solver, not the closed form
  fastest <- replace(numeric(26), 26, 1e-15)
  nearly <- TempoEquilibrium(Q, bin$lambda + fastest, bin$mu)
  expect_equal(nearly$p, gaussian, tolerance = 1e-9)
})

test_that("Round-off in Q's diagonal does not reach the growth rate", {
  grid <- TempoGrid(16, c(-3, 3), 12, location = "bm")
  Q <- TempoGenerator(grid, 0.306)
  bin <- BinRates(grid, 0.47, 0.136)
  rounded <- Q
  diag(rounded) <- diag(Q) * (1 + rep_len(c(2, -2), 16) * .Machine$double.eps)
  expect_identical(TempoEquilibrium(rounded, bin$lambda, bin$mu),
                   TempoEquilibrium(Q, bin$lambda, bin$mu))
  expect_equal(TempoEquilibrium(Q - 0.1 * diag(16))$growth, -0.1, tolerance = 1e-13)
})

test_that("Equilibrium handles equal and tiny net rates", {
  grid <- TempoGrid(16, c(-3, 3), 1)
  Q <- TempoGenerator(grid, 0.3)
  # Equal rates leave the detailed-balance law; growth is the common rate
  for (r in c(0.3, -0.3)) {
    eq <- TempoEquilibrium(Q, max(r, 0), max(-r, 0))
    expect_equal(eq$growth, r, tolerance = 1e-14)
    expect_equal(eq$p, TempoEquilibrium(Q)$p, tolerance = 1e-10)
  }
  # Net rates of one sign that include zero bound the growth rate at zero
  for (sign in c(1, -1)) {
    r <- sign * replace(numeric(16), 1, 1e-9)
    eq <- TempoEquilibrium(Q, r)
    expect_equal(eq$growth, sum(r * eq$p), tolerance = 1e-9)
    expect_equal(eq$growth, sum(r * TempoEquilibrium(Q)$p), tolerance = 1e-6)
  }
})

test_that("Mean log-tempo from x0 = 0 is exactly 0 when r = theta", {
  grid <- coreGrid()
  Q <- TempoGenerator(grid, 0.01)
  rates <- BinRates(grid, 0.51, 0.5)
  p <- TempoDistribution(c(10, 100, 200), Q, rates$lambda, rates$mu,
                         start = 81)
  expect_equal(as.vector(p %*% grid$x), numeric(3), tolerance = 1e-9)
  # Forward counts sum to the backward mean diversity (duality)
  n <- TempoDistribution(100, Q, rates$lambda, rates$mu, start = 61,
                         normalize = FALSE)
  expect_equal(sum(n), DiversityMoments(100, Q, rates$lambda,
                                        rates$mu)$mean[1, 61],
               tolerance = 1e-8)
})

test_that("Branch w is Exp(lambda + mu) in every bin (eq. 12)", {
  grid <- coreGrid()
  for (scheme in c("central", "upwind", "sqra")) {
    Q <- TempoGenerator(grid, 0.01, scheme = scheme)
    rates <- BinRates(grid, 0.51, 0.5)
    w <- BranchExpectation(Q, rates$lambda + rates$mu, exp(grid$x))
    expect_equal(w, rep(1 / 1.01, 161), tolerance = 1e-10)
  }
  Q <- TempoGenerator(grid, 0.01)
  durations <- BranchExpectation(Q, rates$lambda + rates$mu)
  expect_equal(durations[c(61, 81, 101)], c(7.244, 0.9998, 0.138),
               tolerance = 2e-3)
})

test_that("Branch-duration density integrates to one, with the right mean", {
  grid <- TempoGrid(41, c(-4, 4), location = "bm")
  Q <- TempoGenerator(grid, 0.01)
  rates <- BinRates(grid, 0.51, 0.5)
  out <- rates$lambda + rates$mu
  t <- seq(0, 60, by = 0.002)
  f <- BranchDurationDensity(t, Q, out)[, c(21, 26)]
  Trapz <- function(y) sum((y[-1] + y[-length(y)]) / 2) * 0.002
  expect_equal(apply(f, 2, Trapz), c(1, 1), tolerance = 1e-5)
  expect_equal(apply(f * t, 2, Trapz),
               BranchExpectation(Q, out)[c(21, 26)], tolerance = 1e-4)
})

test_that("SurvivorDiversity() matches the birth-death generating function", {
  Q <- TempoGenerator(TempoGrid(7, c(-2, 2), location = "bm"), 0.1)
  lambda <- 0.6
  mu <- 0.4
  horizon <- 20
  t <- c(0, 5, 12, 20)
  out <- SurvivorDiversity(t, Q, lambda, mu, horizon)
  Pgf <- function(time, z) {
    decay <- exp(-(lambda - mu) * time)
    (mu * (1 - z) - (mu - lambda * z) * decay) /
      (lambda * (1 - z) - (mu - lambda * z) * decay)
  }
  survival <- 1 - Pgf(horizon, 0)
  eps <- 1e-6
  expected <- vapply(t, function(time) {
    q <- Pgf(horizon - time, 0)
    deriv <- (Pgf(time, q + eps) - Pgf(time, q - eps)) / (2 * eps)
    (exp((lambda - mu) * time) - q * deriv) / survival
  }, 0)
  expect_equal(out$species[, 4], expected, tolerance = 1e-6)
  expect_equal(out$lineages[c(1, 4), 4],
               c(1, exp((lambda - mu) * horizon) / survival),
               tolerance = 1e-8)
  expect_error(SurvivorDiversity(30, Q, lambda, mu, horizon), "horizon")
})

test_that("AncestralTempo() weights the prior by expected descendants", {
  grid <- TempoGrid(41, c(-4, 4), location = "bm")
  Q <- TempoGenerator(grid, 0.01)
  rates <- BinRates(grid, 0.51, 0.5)
  oneHot <- replace(numeric(41), 25, 1)
  anc <- AncestralTempo(c(0, 50), grid$x, Q, rates$lambda, rates$mu, oneHot)
  expect_equal(anc[, "mean"], rep(grid$x[25], 2))
  expect_equal(anc[, "sd"], c(0, 0))
  prior <- TempoEquilibrium(Q, rates$lambda, rates$mu)$p
  anc <- AncestralTempo(c(0, 100), grid$x, Q, rates$lambda, rates$mu, prior)
  expect_equal(anc[1, "mean"], sum(prior * grid$x), ignore_attr = TRUE)
  expect_gt(anc[2, "mean"], anc[1, "mean"])
})


test_that("TempoEquilibrium() raises infeasibleProposal on non-finite input (regression)", {
  grid <- TempoGrid(16, c(-3, 3), 0.5)
  Q <- TempoGenerator(grid, 1, 1, "central")
  expect_error(TempoEquilibrium(Q, NaN, 0.1), class = "infeasibleProposal")
  expect_error(TempoEquilibrium(Q, Inf, 0), class = "infeasibleProposal")
  Qbad <- Q; Qbad[1, 1] <- NaN
  expect_error(TempoEquilibrium(Qbad, 0.05, 0.04), class = "infeasibleProposal")
  expect_error(TempoEquilibrium(Q, 0.1, NaN), class = "infeasibleProposal")
  Qinf <- Q; Qinf[2, 1] <- Inf
  expect_error(TempoEquilibrium(Qinf, 0.05, 0.04), class = "infeasibleProposal")
  lam <- rep(0.05, nrow(Q)); lam[3] <- NaN
  expect_error(TempoEquilibrium(Q, lam, 0.04), class = "infeasibleProposal")
  # Finite input is unaffected
  expect_equal(sum(TempoEquilibrium(Q, 0.05, 0.04)[["p"]]), 1, tolerance = 1e-10)
})

test_that("DiversityMoments() needs sorted, non-negative times", {
  Q <- TempoGenerator(TempoGrid(5, c(-1, 1)), 0.1)
  expect_error(DiversityMoments(c(2, 1), Q, 1, 0.5), "sorted")
  expect_error(DiversityMoments(-1, Q, 1, 0.5), "non-negative")
})
