test_that("CladeSizeDistribution() matches the birth-death geometric law", {
  Q <- TempoGenerator(TempoGrid(5, c(-1, 1), location = "bm"), 0.1)
  lambda <- 0.51
  mu <- 0.5
  time <- 5
  e <- exp((lambda - mu) * time)
  a <- mu * (e - 1) / (lambda * e - mu)
  b <- lambda * (e - 1) / (lambda * e - mu)
  expected <- c(a, (1 - a) * (1 - b) * b^(0:29))
  p <- CladeSizeDistribution(time, Q, lambda, mu, start = c(1, 3), nMax = 30)
  expect_equal(dim(p), c(31, 2))
  expect_equal(p[, 2], expected, tolerance = 1e-8)
  expect_error(CladeSizeDistribution(time, Q, lambda, mu, 1, 30, nPoint = 16),
               "nPoint")
  expect_error(CladeSizeDistribution(time, Q, lambda, mu, 1, 30, nPoint = 63),
               "nPoint")
})

test_that("CladeSizeDistribution() agrees with moments and runs in parallel", {
  grid <- TempoGrid(21, c(-3, 3), location = "bm")
  Q <- TempoGenerator(grid, 0.05)
  rates <- BinRates(grid, 0.51, 0.5)
  p <- CladeSizeDistribution(10, Q, rates$lambda, rates$mu, start = 11,
                             nMax = 200, cores = 2L)
  n <- 0:200
  extinct <- ExtinctionProbability(10, Q, rates$lambda, rates$mu)[1, 11]
  mom <- DiversityMoments(10, Q, rates$lambda, rates$mu, second = TRUE)
  expect_equal(p[1], extinct, tolerance = 1e-8)
  expect_equal(sum(n * p), mom$mean[1, 11], tolerance = 1e-4)
  expect_equal(sum(n * n * p), mom$meanSquare[1, 11], tolerance = 1e-3)
  expect_equal(sum(p), 1, tolerance = 1e-6) # Truncated at nMax
})

test_that("CladeSizeDistribution(nNode = ) interpolates the contour", {
  grid <- TempoGrid(11, c(-3, 3), location = "bm")
  Q <- TempoGenerator(grid, 0.05)
  rates <- BinRates(grid, 0.51, 0.5)
  Size <- function(nNode, nPoint = 1024) {
    CladeSizeDistribution(20, Q, rates$lambda, rates$mu, start = c(3, 6), nMax = 200,
                          nPoint = nPoint, nNode = nNode)
  }
  every <- Size(NULL)
  expect_equal(Size(20), every, tolerance = 1e-8)
  expect_gt(max(abs(Size(4) - every)), 1e-6)
  # An odd `nNode` has a node mid-arc, where contour points lie
  expect_equal(Size(21), every, tolerance = 1e-8)
  # `nPoint` need not be a power of two; at 374 the last angle rounds above pi
  expect_gt(2 * pi * 187 / 374, pi)
  expect_equal(Size(20, 1000), every, tolerance = 1e-8)
  # (small n only: on so few points, solver error grows with n)
  small <- 1:41
  expect_equal(Size(20, 374)[small, ], every[small, ], tolerance = 1e-8)
  # Columns follow `start`
  expect_equal(
    CladeSizeDistribution(20, Q, rates$lambda, rates$mu, start = 6, nMax = 200, nPoint = 1024)[, 1],
    every[, 2]
  )
  for (bad in list(0, 3, 24.5, NA)) {
    expect_error(Size(bad), "`nNode` must be")
  }
})

test_that(".ContourArcs() covers the half contour, and .InterpolateArcs() is exact at nodes", {
  angle <- pi * (0:8) / 8
  arcs <- .ContourArcs(angle, 3)
  expect_length(arcs$node, 3 * 3)
  expect_true(all(abs(arcs$position) <= 1 + 1e-12))
  # Quadratics are reproduced by three nodes
  expect_equal(.InterpolateArcs((1 + 2i) * arcs$node^2, arcs), (1 + 2i) * angle^2)
  expect_equal(.ContourArcs(angle[c(1, 9)], 3)$arc, c(1, 1))
  # A contour point that is a node takes the node's value
  arcs$position[[4]] <- arcs$chebyshev[[2]]
  g <- seq_along(arcs$node)
  expect_equal(.InterpolateArcs(g, arcs)[[4]], matrix(g, 3)[2, arcs$arc[[4]]])
})
