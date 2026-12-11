#' Log-tempo grid
#'
#' Equally spaced log-tempo bins in standardized units \eqn{z}.
#'
#' Bins are equally spaced in \eqn{z}, so a path stored as bin indices stays
#' valid when \eqn{s} changes.
#' The `location` fixes where log-tempo \eqn{x} sits on the grid (spec
#' `dev/spec/tempo-location.md`):
#'  - `mean` (default): \eqn{x = s z - s^2/2}. The lineage-time stationary
#'    law of \eqn{x} is \eqn{N(-s^2/2, s^2)}, centred on the grid, so
#'    \eqn{E[e^x] = 1} and every rate parameter is a lineage-mean rate;
#'  - `bm`: \eqn{x = s z}, Budd & Mann's parameterization (Ornstein-Uhlenbeck
#'    mean 0), whose lineage-stationary law is \eqn{N(-\alpha s^2, s^2)}.
#'
#' With `xRange` the grid is instead centred on log-tempo itself (#146): the
#' bin centres \eqn{x_k} are equally spaced on `xRange` whatever \eqn{s}, and
#' \eqn{z_k} and the spacing \eqn{h} in \eqn{z} follow by the change of
#' variable (\eqn{z = (x + s^2/2)/s} under `mean`, \eqn{z = x/s} under `bm`;
#' \eqn{h = \Delta x / s}), so that [TempoGenerator()] builds the same
#' generator as on a `z` grid with those bins.
#'
#' @param nBin Integer giving the number of bins, \eqn{K}.
#' @param zRange Numeric vector giving the lowest and highest bin centres, in
#' units of `s`.
#' @param s Positive numeric giving the stationary standard deviation of
#' log-tempo.
#' @param location Character string specifying the tempo location: `mean` or
#' `bm` (see Details).
#' @param xRange Optional numeric vector giving the lowest and highest bin
#' centres in log-tempo; if given, `zRange` is ignored (see Details).
#' @returns `TempoGrid()` returns an object of class `TempoGrid`: a list with
#' elements `z` (bin centres in units of `s`), `x` (log-tempo), `h`
#' (spacing in `z`), `s` and `location`; with `xRange`, also `space`
#' (`"x"`) and `dx` (spacing in `x`).
#' @examples
#' grid <- TempoGrid(51, c(-5, 5))
#' range(grid$x)
#' @family dCET numerics
#' @export
TempoGrid <- function(nBin, zRange = c(-5, 5), s = 1,
                      location = c("mean", "bm"), xRange = NULL) {
  location <- match.arg(location)
  nBin <- as.integer(nBin)
  if (length(nBin) != 1L || is.na(nBin) || nBin < 2L) {
    stop("`nBin` must be a single integer >= 2")
  }
  if (length(s) != 1L || !isTRUE(s > 0)) {
    stop("`s` must be a single positive number")
  }
  if (!is.null(xRange)) {
    .CheckRange(xRange, "xRange")
    # Fixed log-tempo bins (#146); z and h by the change of variable
    x <- seq(xRange[[1]], xRange[[2]], length.out = nBin)
    dx <- (xRange[[2]] - xRange[[1]]) / (nBin - 1L)
    offset <- if (location == "mean") s * s / 2 else 0
    return(structure(
      list(z = (x + offset) / s, x = x, h = dx / s, s = s, location = location,
           space = "x", dx = dx),
      class = "TempoGrid"
    ))
  }
  if (length(zRange) != 2L || !isTRUE(zRange[[2]] > zRange[[1]])) {
    stop("`zRange` must be an increasing pair")
  }
  z <- seq(zRange[[1]], zRange[[2]], length.out = nBin)
  structure(
    list(z = z, x = s * z - if (location == "mean") s * s / 2 else 0,
         h = (zRange[[2]] - zRange[[1]]) / (nBin - 1L), s = s, location = location),
    class = "TempoGrid"
  )
}

#' Discretized tempo generator
#'
#' Constructs the generator \eqn{Q = \mathrm{diag}(e^{\alpha x_k}) A} of
#' discretized covariant tempo, where the tridiagonal \eqn{A} discretizes the
#' Ornstein-Uhlenbeck operator \eqn{-\theta (z - \zeta) f' + \theta f''} with
#' reflecting ends.
#' The drift centre is \eqn{\zeta = \alpha s} on a grid with
#' `location = "mean"`, which centres the stationary law of \eqn{Q} on the
#' grid (\eqn{N(0, 1)} in \eqn{z}), and \eqn{\zeta = 0} with
#' `location = "bm"`.
#'
#' Central differences are second order, but have non-negative rates only if
#' \eqn{h \max_k |z_k - \zeta| \le 2}; this is enforced.
#' Upwind differences are always valid, but first order, adding numerical
#' diffusion \eqn{\theta |z - \zeta| h / 2}.
#' The square-root approximation is second order and always valid, and the
#' stationary law of \eqn{Q} is exactly the Gaussian on the grid when
#' \eqn{\zeta = \alpha s}.
#' Central and upwind schemes satisfy \eqn{(A (z - \zeta))_k =
#' -\theta (z_k - \zeta)} exactly in the interior.
#'
#' @param grid A [`TempoGrid`][TempoGrid()].
#' @param theta Positive numeric giving the mean-reversion rate per unit
#' tempo-time.
#' @param alpha Numeric giving the tempo self-rate exponent.
#' @param scheme Character string specifying the discretization:
#'  - `central`: central differences;
#'  - `upwind`: first-order upwind differences;
#'  - `sqra`: square-root approximation.
#'
#' `NULL` selects `sqra` on a `mean` grid and `central` on a `bm` grid.
#' @returns `TempoGenerator()` returns a \eqn{K \times K} generator matrix:
#' non-negative off-diagonal entries; rows summing to zero.
#' @references
#' Budd GE, Mann RP (2025). Evolutionary tempo, supertaxa, and living fossils.
#' Systematic Biology 74:917--934. \doi{10.1093/sysbio/syaf020}
#' @examples
#' Q <- TempoGenerator(TempoGrid(21, c(-4, 4)), theta = 0.01)
#' range(rowSums(Q))
#' @family dCET numerics
#' @export
TempoGenerator <- function(grid, theta, alpha = 1, scheme = NULL) {
  if (!inherits(grid, "TempoGrid")) {
    stop("`grid` must be a TempoGrid")
  }
  location <- .GridLocation(grid)
  scheme <- .Scheme(scheme, location)
  if (length(theta) != 1L || !isTRUE(theta > 0)) {
    stop("`theta` must be a single positive number")
  }
  centre <- if (location == "mean") alpha * grid[["s"]] else 0
  .OUBlock(grid[["z"]], grid[["h"]], theta, scheme, centre) *
    exp(alpha * grid[["x"]])
}

# An increasing pair of finite numbers
.CheckRange <- function(range, name) {
  if (!is.numeric(range) || length(range) != 2L || !all(is.finite(range)) ||
      !isTRUE(range[[2]] > range[[1]])) {
    stop("`", name, "` must be an increasing pair")
  }
}

# Location of a grid; grids built before #116 carry none and are "bm"
.GridLocation <- function(grid) {
  if (is.null(grid[["location"]])) .LegacyLocation("grid") else grid[["location"]]
}

# Objects saved before #116 carry no location and are read as "bm", Budd &
# Mann's parameterization, which is not the model of an empirical analysis.
# Warn, once per session and kind of object, with class `legacyLocation`.
.legacyWarned <- new.env(parent = emptyenv())
.LegacyLocation <- function(what) {
  if (is.null(.legacyWarned[[what]])) {
    assign(what, TRUE, envir = .legacyWarned)
    warning(structure(
      class = c("legacyLocation", "warning", "condition"),
      list(message = paste0(
        "This ", what, " has no tempo location (saved before #116); it is read as ",
        "location = \"bm\", Budd & Mann's parameterization. Rebuild it to use the ",
        "default lineage-mean location."), call = NULL)))
  }
  "bm"
}

# Default scheme for a tempo location
.Scheme <- function(scheme, location) {
  if (is.null(scheme)) {
    return(if (location == "mean") "sqra" else "central")
  }
  match.arg(scheme, c("central", "upwind", "sqra"))
}

.OUBlock <- function(z, h, theta, scheme, centre = 0) {
  nBin <- length(z)
  base <- theta / (h * h)
  y <- z - centre
  rates <- switch(
    scheme,
    central = {
      if (h * max(abs(y)) > 2 * (1 + 1e-12)) {
        # An infeasible proposal inside MCMC moves (the bound depends on s
        # under "mean"); an error everywhere else
        .Infeasible(paste0("Central scheme needs h * max|z - centre| <= 2 (here ",
                           signif(h * max(abs(y)), 4), "); increase `nBin` or use \"sqra\""))
      }
      list(up = base - theta * y / (2 * h), down = base + theta * y / (2 * h))
    },
    upwind = list(up = base + theta * pmax(-y, 0) / h,
                  down = base + theta * pmax(y, 0) / h),
    sqra = {
      u <- y * y / 2
      list(up = base * exp(-(c(u[-1], 0) - u) / 2),
           down = base * exp(-(c(0, u[-nBin]) - u) / 2))
    }
  )
  .Tridiagonal(rates[["up"]], rates[["down"]])
}

# Up-rates to k + 1 and down-rates to k - 1; reflecting ends.
.Tridiagonal <- function(up, down) {
  nBin <- length(up)
  up[nBin] <- 0
  down[1] <- 0
  ret <- matrix(0, nBin, nBin)
  lower <- seq_len(nBin - 1L)
  ret[cbind(lower, lower + 1L)] <- up[lower]
  ret[cbind(lower + 1L, lower)] <- down[-1]
  diag(ret) <- -(up + down)
  ret
}

#' Budd & Mann's discretization
#'
#' Reproduces the method-of-lines operator of Budd & Mann's supplementary
#' code: ReacTran `tran.1D()` on `nCell` finite-volume cells, with centred
#' second differences for diffusion and a backward difference for the drift
#' at every \eqn{x}.
#'
#' The fixed drift difference is upwind for \eqn{x > 0} and downwind for
#' \eqn{x < 0}, giving effective diffusion \eqn{\theta(s^2 + x h / 2)}.
#' Down-rates are negative for \eqn{x < -s^2 / h}, so `Q` is not a valid
#' generator there.  Use it only to reproduce published values.
#'
#' @inheritParams TempoGenerator
#' @inheritParams TempoGrid
#' @param nCell Integer giving the number of grid cells.
#' @param xRange Numeric vector giving the limits of the log-tempo domain.
#' @returns `BuddMannGenerator()` returns a list with elements `x` (cell
#' centres), `h` (cell width) and `Q` (rate matrix with zero row sums).
#' @examples
#' bm <- BuddMannGenerator()
#' bm$h
#' @family dCET numerics
#' @export
BuddMannGenerator <- function(nCell = 101, xRange = c(-10, 10),
                              theta = 0.01, s = 1, alpha = 1) {
  h <- (xRange[[2]] - xRange[[1]]) / nCell
  x <- xRange[[1]] + h * (seq_len(nCell) - 0.5)
  diffusion <- theta * s * s / (h * h)
  q <- .Tridiagonal(rep(diffusion, nCell), diffusion + theta * x / h)
  list(x = x, h = h, Q = q * exp(alpha * x))
}

#' Per-bin rates
#'
#' @param grid A [`TempoGrid`][TempoGrid()], or numeric vector of log-tempos.
#' @param lambda,mu,psi Non-negative numerics giving speciation, extinction
#' and fossil-sampling rates at unit tempo.
#' @param beta,delta Numerics giving the coupling of diversification and of
#' fossil sampling to tempo.
#' @returns `BinRates()` returns a list of vectors `lambda`, `mu` and `psi`,
#' with \eqn{\lambda_k = \lambda e^{\beta x_k}},
#' \eqn{\mu_k = \mu e^{\beta x_k}} and \eqn{\psi_k = \psi e^{\delta x_k}}.
#' @examples
#' BinRates(TempoGrid(5, c(-2, 2)), lambda = 0.51, mu = 0.5)
#' @family dCET numerics
#' @export
BinRates <- function(grid, lambda, mu, psi = 0, beta = 1, delta = 0) {
  x <- if (inherits(grid, "TempoGrid")) grid[["x"]] else grid
  list(lambda = lambda * exp(beta * x), mu = mu * exp(beta * x),
       psi = psi * exp(delta * x))
}
