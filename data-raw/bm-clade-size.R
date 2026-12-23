# Clade-size distribution at T = 500 (Budd & Mann Figs 1A, 1B and 4B), under
# their discretization and on a converged grid (#10).  Their evalQ solves the
# generating function at 2^21 points on the unit circle; here 2^22 points (2^20
# for Fig 4B, which needs every start bin) are interpolated from about 500
# solves.  Writes to data-raw/bm-results/:
#   pn-budd-mann.rds, pn-central-101.rds   P(n) for n = 0..50 000, from x0 = 0
#   clade-size.csv   Fig 1A and 1B summaries, for several numerical settings,
#                    with the moments that DiversityMoments() gives
#   fig4b.csv        Fig 4B: tempo at time t of members of a clade of size N
# Run from the package root: about 13 min on one core.
library("EvoTempo")
outDir <- "data-raw/bm-results"
horizon <- 500
bm <- BuddMannGenerator()
# Mean clade size within 0.06% of K = 401 on +-10; see convergence.csv
grid <- TempoGrid(101, c(-5, 5), location = "bm")
schemes <- list(
  "budd-mann" = list(x = bm$x, Q = bm$Q),
  "central-101" = list(x = grid$x, Q = TempoGenerator(grid, 0.01))
)

# Fig 1A and 1B from P(n), n = 0, 1, ...
Summarize <- function(p) {
  q <- p[-1] / (1 - p[[1]])
  n <- seq_along(q)
  cdf <- cumsum(q)
  # Two sister clades that both survive: P(smaller share <= 0.05), and the first
  # bar of their Fig 1B, P(first sister's share < 0.05), strict as in their code
  small <- n[19 * n < length(q)]
  c(lt1000 = cdf[[999]], gt50000 = 1 - cdf[[50000]],
    share = 2 * sum(q[small] * (1 - cdf[19 * small - 1])),
    firstBar = sum(q[small] * (1 - cdf[19 * small])),
    meanClade = sum(n * q), experienced = sum(n ^ 2 * q) / sum(n * q))
}
settings <- data.frame(nNode = c(24, 20, 24), log2Point = c(22, 22, 21), damping = c(1e-2, 1e-2, 1e-3))

sizes <- list()
fig4b <- list()
for (scheme in names(schemes)) {
  x <- schemes[[scheme]]$x
  Q <- schemes[[scheme]]$Q
  rates <- BinRates(x, 0.51, 0.5)
  zero <- which.min(abs(x))
  Size <- function(start, nMax, nPoint, nNode, damping) {
    CladeSizeDistribution(horizon, Q, rates$lambda, rates$mu, start = start, nMax = nMax, nPoint = nPoint,
                          radius = damping ^ (1 / nPoint), rtol = 1e-12, atol = 1e-16, nNode = nNode)
  }
  mom <- DiversityMoments(horizon, Q, rates$lambda, rates$mu, second = TRUE)
  survival <- 1 - ExtinctionProbability(horizon, Q, rates$lambda, rates$mu)[1, ]

  for (i in seq_len(nrow(settings))) {
    set <- settings[i, ]
    p <- Size(zero, 2 ^ set$log2Point - 1, 2 ^ set$log2Point, set$nNode, set$damping)[, 1]
    if (i == 1) saveRDS(cbind(p[1:50001]), file.path(outDir, sprintf("pn-%s.rds", scheme)))
    sizes[[length(sizes) + 1]] <- data.frame(
      scheme, set, t(Summarize(p)), exactMeanClade = mom$mean[1, zero] / survival[[zero]],
      exactExperienced = mom$meanSquare[1, zero] / mom$mean[1, zero]
    )
  }

  # Fig 4B (their eq. 8), with their start law: the tempo of a lineage after 500
  # Myr from the highest bin, and their N, the experienced size over start tempos
  startLaw <- as.vector(TempoDistribution(horizon, Q, rates$lambda, rates$mu, start = length(x)))
  conditioned <- startLaw / survival
  N <- round(sum(mom$meanSquare[1, ] * conditioned) / sum(mom$mean[1, ] * conditioned))
  pN <- Size(seq_along(x), N, 2 ^ 20, 24, 1e-4)[N + 1, ]
  weight <- pN * startLaw / sum(pN * startLaw)
  time <- c(0, 1, 5, 10, 25, 50, 100, 200, 300, 400, 500)
  tempo <- matrix(0, length(time), length(x))
  for (k in seq_along(x)) {
    tempo <- tempo + weight[[k]] * rbind(
      as.numeric(seq_along(x) == k),
      TempoDistribution(time[-1], Q, rates$lambda, rates$mu, start = k)
    )
  }
  meanTempo <- as.vector(tempo %*% x)
  fig4b[[scheme]] <- data.frame(scheme, N, pN = sum(pN * startLaw), time, mean = meanTempo,
                                sd = sqrt(as.vector(tempo %*% x ^ 2) - meanTempo ^ 2))
}
sizes <- do.call(rbind, sizes)
fig4b <- do.call(rbind, fig4b)
write.csv(sizes, file.path(outDir, "clade-size.csv"), row.names = FALSE)
write.csv(fig4b, file.path(outDir, "fig4b.csv"), row.names = FALSE)
print(sizes, digits = 7)
print(fig4b, digits = 5, row.names = FALSE)
