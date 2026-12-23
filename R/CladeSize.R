#' Clade-size distribution
#'
#' Probability \eqn{P_k(n_t = n)} that a clade founded by one lineage in bin
#' \eqn{k} has \eqn{n} species after time \eqn{t}, for
#' \eqn{n = 0, \dots, n_\mathrm{max}}.
#'
#' The probability generating function \eqn{G_k(t, z)} (Budd & Mann, eq. 2)
#' is solved at `nPoint` points on a circle of radius `radius` < 1, and
#' inverted by FFT (Cauchy's formula).
#' The radius damps aliasing: mass at \eqn{n + m \cdot} `nPoint` contributes
#' at most `radius ^ nPoint` relative error, while solver error is amplified
#' by `radius ^ -n`.  The defaults bound aliasing at \eqn{10^{-10}} with
#' `nPoint` \eqn{\ge 4 (n_\mathrm{max} + 1)}.
#'
#' On the contour, \eqn{G_k} varies quickly only near \eqn{z = 1}.  With
#' `nNode` set, it is solved at `nNode` Chebyshev nodes on each of about
#' \eqn{\log_2}(`nPoint`) arcs, whose lengths halve towards \eqn{z = 1}, and
#' interpolated to the contour points, which makes clade sizes in the millions
#' practical.  With 20-24 nodes and the default `radius`, the interpolation
#' error is below that of the solver; raising `nNode` tests it.  For large
#' \eqn{n}, where solver error is amplified, use a `radius` closer to 1, such as
#' `1e-2 ^ (1 / nPoint)`.
#'
#' @inheritParams ExtinctionProbability
#' @param time Numeric giving the clade age.
#' @param start Integer vector giving the founding bins to report.
#' @param nMax Integer giving the largest clade size to report.
#' @param nPoint Even integer giving the number of contour points.
#' @param radius Numeric giving the contour radius.
#' @param nNode Integer giving the number of nodes per arc at which to solve;
#' `NULL` solves at every contour point.
#' @param cores Integer giving the number of parallel worker processes.
#' @returns `CladeSizeDistribution()` returns a matrix with rows
#' \eqn{n = 0, \dots, n_\mathrm{max}} and one column per element of `start`.
#' @examples
#' grid <- TempoGrid(21, c(-3, 3))
#' Q <- TempoGenerator(grid, theta = 0.01)
#' rates <- BinRates(grid, lambda = 0.51, mu = 0.5)
#' p <- CladeSizeDistribution(10, Q, rates$lambda, rates$mu, start = 11,
#'                            nMax = 20)
#' sum(p) # Close to one: few clades exceed 20 species after 10 Myr
#' @family dCET numerics
#' @importFrom deSolve zvode
#' @importFrom parallel clusterCall makeCluster parLapply stopCluster
#' @importFrom stats fft
#' @export
CladeSizeDistribution <- function(time, Q, lambda, mu, start, nMax,
                                  nPoint = 2^ceiling(log2(4 * (nMax + 1))),
                                  radius = 1e-10^(1 / nPoint), cores = 1L,
                                  rtol = 1e-10, atol = 1e-14, nNode = NULL) {
  if (nPoint <= nMax || nPoint %% 2 != 0) {
    stop("`nPoint` must be even and exceed `nMax`")
  }
  if (!is.null(nNode) && !isTRUE(nNode >= 4 && nNode %% 1 == 0)) {
    stop("`nNode` must be NULL or a whole number of at least 4")
  }
  nBin <- nrow(Q)
  lambda <- rep_len(lambda, nBin)
  mu <- rep_len(mu, nBin)
  sigma <- lambda + mu
  Solve <- function(z0) {
    deSolve::zvode(
      rep(z0, nBin), c(0, time),
      function(t, y, p) list(mu - sigma * y + lambda * y * y + as.vector(Q %*% y)),
      parms = NULL,
      jacfunc = function(t, y, p) Q + diag(2 * lambda * y - sigma),
      jactype = "fullusr", rtol = rtol, atol = atol, maxsteps = 1e6
    )[2, -1L][start]
  }
  half <- seq_len(nPoint %/% 2L + 1L)
  angle <- 2 * pi * (half - 1) / nPoint
  arcs <- if (!is.null(nNode)) .ContourArcs(angle, nNode)
  z <- radius * exp(1i * if (is.null(arcs)) angle else arcs$node)
  values <- if (cores > 1L) {
    cl <- makeCluster(cores)
    on.exit(stopCluster(cl))
    SetPaths <- function(paths) .libPaths(paths)
    environment(SetPaths) <- globalenv()
    clusterCall(cl, SetPaths, .libPaths())
    parLapply(cl, z, Solve)
  } else {
    lapply(z, Solve)
  }
  values <- matrix(unlist(values), length(z), length(start), byrow = TRUE)
  # G(conj(z)) = conj(G(z)): the second half of the contour is conjugate
  mirror <- rev(half[-c(1L, length(half))])
  n <- 0:nMax
  apply(values, 2, function(g) {
    if (!is.null(arcs)) g <- .InterpolateArcs(g, arcs)
    Re(fft(c(g, Conj(g[mirror]))))[n + 1L]
  }) / nPoint / radius^n
}

# Arcs [0, a], [a, 2a], [2a, 4a], ..., [pi / 2, pi] of the upper half contour,
# with `a` at most two contour points, and the Chebyshev nodes of each.  An arc
# other than the first is as far from z = 1, the point nearest G's singularity,
# as it is long, so interpolation on it converges geometrically in `nNode`.
.ContourArcs <- function(angle, nNode) {
  nArc <- max(1, ceiling(log2(length(angle) - 1)))
  edge <- c(0, pi / 2^((nArc - 1):0))
  k <- seq_len(nNode)
  phase <- (2 * k - 1) * pi / (2 * nNode)
  centre <- (edge[-1] + edge[-length(edge)]) / 2
  halfWidth <- diff(edge) / 2
  arc <- findInterval(angle, edge, all.inside = TRUE)
  list(
    node = as.vector(outer(cos(phase), halfWidth) + rep(centre, each = nNode)),
    arc = arc,
    position = (angle - centre[arc]) / halfWidth[arc],
    chebyshev = cos(phase),
    weight = (-1)^k * sin(phase)
  )
}

# Barycentric interpolation of the values `g` at the nodes to the contour points
.InterpolateArcs <- function(g, arcs) {
  nNode <- length(arcs$chebyshev)
  g <- matrix(g, nNode)
  above <- below <- 0
  exact <- integer(length(arcs$arc))
  for (j in seq_len(nNode)) {
    gap <- arcs$position - arcs$chebyshev[[j]]
    exact[gap == 0] <- j
    w <- arcs$weight[[j]] / gap
    above <- above + w * g[j, arcs$arc]
    below <- below + w
  }
  out <- above / below
  onNode <- which(exact > 0L)
  out[onNode] <- g[cbind(exact[onNode], arcs$arc[onNode])]
  # Return:
  out
}
