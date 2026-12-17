#' Time tree for dCET inference
#'
#' Converts a rooted, binary time tree into the representation used by the
#' dCET likelihood and samplers: an age (time before present) for every node
#' and a type for every tip.
#'
#' Sampled ancestors are tips on zero-length branches; the node that bears
#' one is a sampled node rather than a bifurcation.
#' Ages are taken, in order of preference, from `ages`; from attributes
#' `nodeTime` and `present` (as set by [ReconstructedTree()], with `present`
#' the simulation duration); or from branch lengths, with the deepest tip at
#' age zero.
#'
#' @param tree A rooted binary tree of class `phylo`, with branch lengths.
#' @param ages Optional numeric vector giving the age of each node (tips, then
#' internal nodes, in the numbering of `tree`).
#' @param tipType Optional character vector giving the type of each tip:
#' `"extant"`, `"fossil"` or `"ancestor"`.
#' Defaults to attribute `tipType` of `tree` (with `"extinct"` read as
#' `"fossil"`), or else to `"ancestor"` for tips on zero-length branches,
#' `"extant"` for tips of age zero, and `"fossil"` otherwise.
#' @param present Numeric giving the time of the present on the scale of
#' attribute `nodeTime`.
#' @param ranges Optional numeric matrix with one row per tip, giving the
#' youngest and oldest admissible age of each fossil (its stratigraphic
#' range), for MCMC moves on fossil ages; defaults to the fixed `ages`.
#' @param tol Numeric giving the tolerance for treating an age or a branch
#' length as zero.
#' @returns `TempoTree()` returns an object of class `TempoTree`: a list with
#' elements `nTip`, `nNode`, `parent` (parent of each node; `NA` at the root),
#' `kids` (matrix of the two children of each internal node), `age`,
#' `tipType`, `sampled` (whether each internal node bears a sampled ancestor),
#' `root` (index of the root node), `postorder` (internal nodes, children
#' before parents), `stem` (length of the root edge, or zero) and `range`
#' (age range of each tip).
#' @examples
#' tree <- structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
#'                        edge.length = c(1, 2, 2, 3), tip.label = c("a", "b", "c"),
#'                        Nnode = 2), class = "phylo")
#' TempoTree(tree)$age
#' @family dCET inference
#' @export
TempoTree <- function(tree, ages = NULL, tipType = NULL, present = NULL,
                      ranges = NULL, tol = 1e-8) {
  if (inherits(tree, "TempoTree")) {
    return(tree)
  }
  if (!inherits(tree, "phylo") || is.null(tree[["edge.length"]])) {
    stop("`tree` must be a phylo object with branch lengths")
  }
  nTip <- length(tree[["tip.label"]])
  nNode <- tree[["Nnode"]]
  edge <- tree[["edge"]]
  nAll <- nTip + nNode
  parent <- rep(NA_integer_, nAll)
  parent[edge[, 2]] <- edge[, 1]
  root <- setdiff(seq_len(nAll), edge[, 2])
  counts <- tabulate(edge[, 1], nAll)
  if (length(root) != 1L || nNode != nTip - 1L ||
      any(counts[nTip + seq_len(nNode)] != 2L)) {
    stop("`tree` must be rooted and binary")
  }
  len <- numeric(nAll)
  len[edge[, 2]] <- tree[["edge.length"]]
  order <- .Preorder(parent, root)
  if (is.null(ages)) {
    nodeTime <- attr(tree, "nodeTime")
    if (!is.null(nodeTime) && !is.null(present)) {
      ages <- present - nodeTime
    } else {
      depth <- numeric(nAll)
      for (v in order[-1]) {
        depth[v] <- depth[parent[v]] + len[v]
      }
      ages <- max(depth[seq_len(nTip)]) - depth
    }
  }
  ages[abs(ages) < tol] <- 0
  if (length(ages) != nAll || any(ages < 0) ||
      any(ages[edge[, 1]] - ages[edge[, 2]] < -tol)) {
    stop("`ages` must be non-negative and decrease from root to tips")
  }
  if (is.null(tipType)) {
    tipType <- attr(tree, "tipType")
    if (is.null(tipType)) {
      tipType <- ifelse(len[seq_len(nTip)] < tol, "ancestor",
                        ifelse(ages[seq_len(nTip)] == 0, "extant", "fossil"))
    }
    tipType[tipType == "extinct"] <- "fossil"
  }
  if (length(tipType) != nTip ||
      !all(tipType %in% c("extant", "fossil", "ancestor"))) {
    stop("`tipType` must give \"extant\", \"fossil\" or \"ancestor\" per tip")
  }
  if (any(ages[seq_len(nTip)][tipType == "extant"] != 0)) {
    stop("Extant tips must have age zero")
  }
  kids <- matrix(0L, nNode, 2)
  for (i in seq_len(nNode)) {
    kids[i, ] <- edge[edge[, 1] == nTip + i, 2]
  }
  isAncestor <- c(tipType == "ancestor", logical(nNode))
  sampled <- isAncestor[kids[, 1]] | isAncestor[kids[, 2]]
  if (any(isAncestor[kids[, 1]] & isAncestor[kids[, 2]])) {
    stop("A node cannot bear two sampled ancestors")
  }
  # Sampled-ancestor tips sit at their node's age
  saTip <- which(isAncestor)
  ages[saTip] <- ages[parent[saTip]]
  tipAges <- ages[seq_len(nTip)]
  if (is.null(ranges)) {
    ranges <- cbind(tipAges, tipAges)
  }
  ranges <- matrix(ranges, nTip, 2)
  ranges[tipType == "extant", ] <- 0
  if (any(ranges[, 1] > tipAges + tol | ranges[, 2] < tipAges - tol)) {
    stop("Each fossil's age must lie within its range")
  }
  structure(
    list(nTip = nTip, nNode = nNode, parent = parent, kids = kids, age = ages,
         tipType = tipType, sampled = sampled, root = root,
         postorder = rev(order[order > nTip]),
         stem = if (is.null(tree[["root.edge"]])) 0 else tree[["root.edge"]],
         tipLabel = tree[["tip.label"]], range = ranges),
    class = "TempoTree"
  )
}

.Preorder <- function(parent, root) {
  children <- split(seq_along(parent), factor(parent, levels = seq_along(parent)))
  out <- integer(length(parent))
  stack <- root
  i <- 0L
  while (length(stack)) {
    v <- stack[[length(stack)]]
    stack <- stack[-length(stack)]
    i <- i + 1L
    out[i] <- v
    stack <- c(stack, rev(children[[v]]))
  }
  out
}

#' dCET model specification
#'
#' Fixed settings of a dCET analysis: the tempo grid and discretization, the
#' couplings, the sampling scheme, the start-bin prior and the conditioning.
#'
#' The likelihood is the density of the oriented reconstructed tree with
#' labelled tips (spec section 3.4): a factor \eqn{\lambda_k} at each
#' bifurcation, \eqn{\rho} at each extant tip,
#' \eqn{\psi_k[r + (1 - r)E_k(\tau)]} at each fossil tip, and
#' \eqn{\psi_k(1 - r)} at each sampled ancestor, with \eqn{r} the removal
#' probability.
#' With `start = "root"` the root bifurcation carries no \eqn{\lambda} factor
#' and both daughters start in the root bin; with `start = "origin"` a stem
#' branch of length `root.edge` precedes the root, which carries a
#' \eqn{\lambda} factor.
#'
#' With the default `location = "mean"` the lineage-stationary log-tempo is
#' \eqn{N(-s^2/2, s^2)}, so the rate parameters (`lambda`, `mu`, `psi`,
#' `rate`, `theta`) are lineage-mean rates; `location = "bm"` is Budd &
#' Mann's parameterization, with rates at log-tempo 0 (see [TempoGrid()] and
#' `dev/spec/tempo-location.md`).
#'
#' With `grid = "z"` (default) the bins are fixed in units of `s`, so that the
#' log-tempo of every bin moves with `s`.  With `grid = "x"` (#146;
#' `dev/plans/xgrid.md`) they are fixed in log-tempo, on `xRange`, and `s`
#' enters only through the generator and the start-bin prior; the generator
#' is that of a `z` grid with the same bins (see [TempoGrid()]).  A value of
#' `s` is then admissible only if the window holds the law that a `z` grid is
#' centred on (\eqn{N(-s^2/2, s^2)} under `location = "mean"`,
#' \eqn{N(0, s^2)} under `"bm"`) to `cover` standard deviations either side;
#' others are rejected as infeasible proposals inside MCMC moves, and are an
#' error in a direct call.
#'
#' @param nBin Integer giving the number of tempo bins.
#' @param zRange Numeric vector giving the range of bin centres in units of
#' `s` (with `grid = "z"`).
#' @param grid Character string: `z` (bins fixed in units of `s`) or `x`
#' (bins fixed in log-tempo; see Details).
#' @param xRange Numeric vector giving the range of bin centres in log-tempo
#' (with `grid = "x"`, where it is required).
#' @param cover Non-negative numeric giving the number of standard deviations
#' of the tempo law that the window must hold on either side (with
#' `grid = "x"`; see Details).
#' @inheritParams TempoGenerator
#' @inheritParams TempoGrid
#' @param beta,gamma,delta Numerics giving the coupling to tempo of
#' diversification, of character change and of fossil sampling.
#' @param rho Numeric giving the probability of sampling an extant lineage.
#' @param removal Numeric giving the probability that a sampled fossil lineage
#' is removed.
#' @param rootPrior Character string or numeric vector specifying the prior
#' on the start bin:
#'  - `equilibrium`: Perron vector of \eqn{Q^\top + R}, the tempo distribution
#'    of contemporaneous species at equilibrium (spec section 5.4, option 1);
#'  - `stationary`: lineage-stationary law of \eqn{Q};
#'  - `uniform`: equal weights;
#'  - a numeric vector of weights, one per bin.
#' @param condition Character string specifying the survival conditioning:
#'  - `extant`: each root daughter (or the stem) has a sampled extant
#'    descendant (trees without one have likelihood zero);
#'  - `survival`: each has any sampled descendant;
#'  - `none`: no conditioning.
#' @param joint Logical; if `TRUE`, condition on survival given the start bin
#' (joint conditioning); otherwise divide by the prior-averaged survival
#' probability (marginal conditioning).
#' @param start Character string: `root` or `origin` (see Details).
#' @returns `DCETModel()` returns an object of class `DCETModel`.
#' @examples
#' DCETModel(beta = 0)
#' @family dCET inference
#' @export
DCETModel <- function(nBin = 26, zRange = c(-5, 5),
                      scheme = NULL, alpha = 1,
                      beta = 1, gamma = 1, delta = 0, rho = 1, removal = 0,
                      rootPrior = "equilibrium",
                      condition = c("extant", "survival", "none"),
                      joint = FALSE, start = c("root", "origin"),
                      location = c("mean", "bm"), grid = c("z", "x"),
                      xRange = NULL, cover = 5) {
  location <- match.arg(location)
  grid <- match.arg(grid)
  if (grid == "x") {
    if (is.null(xRange)) {
      stop("`grid = \"x\"` needs `xRange`")
    }
    .CheckRange(xRange, "xRange")
    if (!is.numeric(cover) || length(cover) != 1L || !isTRUE(cover >= 0)) {
      stop("`cover` must be a single non-negative number")
    }
  }
  if (is.character(rootPrior)) {
    rootPrior <- match.arg(rootPrior, c("equilibrium", "stationary", "uniform"))
  } else if (length(rootPrior) != nBin || any(rootPrior < 0)) {
    stop("A numeric `rootPrior` needs one non-negative weight per bin")
  }
  structure(
    c(list(nBin = as.integer(nBin), zRange = zRange, scheme = .Scheme(scheme, location),
           alpha = alpha, beta = beta, gamma = gamma, delta = delta, rho = rho,
           removal = removal, rootPrior = rootPrior,
           condition = match.arg(condition), joint = joint,
           start = match.arg(start), location = location, grid = grid),
      if (grid == "x") list(xRange = xRange, cover = cover)),
    class = "DCETModel"
  )
}

# Grid space of a model: "z", or "x" (#146); models saved before #146 are "z"
.GridSpace <- function(model) {
  if (is.null(model[["grid"]])) "z" else model[["grid"]]
}

# Grid, generator, per-bin rates and start prior at parameters `par`
.Setup <- function(par, model) {
  # Models saved before #116 carry no location: Budd & Mann's, with a warning
  location <- if (is.null(model[["location"]])) .LegacyLocation("model") else model[["location"]]
  grid <- if (.GridSpace(model) == "x") {
    .XGrid(model, par[["s"]], location)
  } else {
    TempoGrid(model[["nBin"]], model[["zRange"]], par[["s"]], location)
  }
  Q <- TempoGenerator(grid, par[["theta"]], model[["alpha"]], model[["scheme"]])
  rates <- BinRates(grid, par[["lambda"]], par[["mu"]],
                    if (is.null(par[["psi"]])) 0 else par[["psi"]],
                    model[["beta"]], model[["delta"]])
  prior <- .RootPrior(model[["rootPrior"]], Q, rates, model[["removal"]])
  c(list(grid = grid, Q = Q, prior = prior), rates)
}

# The fixed log-tempo grid of a `grid = "x"` model at `s`; an infeasible
# proposal if the window does not hold the law that a z grid is centred on to
# `cover` sd either side (dev/plans/xgrid.md)
.XGrid <- function(model, s, location) {
  grid <- TempoGrid(model[["nBin"]], s = s, location = location,
                    xRange = model[["xRange"]])
  cover <- model[["cover"]]
  z <- grid[["z"]]
  tol <- 1e-9 * max(1, cover)
  if (z[[1]] > -cover + tol || z[[length(z)]] < cover - tol) {
    .Infeasible(paste0(
      "The x window [", signif(grid[["x"]][[1]], 6), ", ",
      signif(grid[["x"]][[length(z)]], 6), "] does not hold the tempo law to ",
      cover, " sd at s = ", signif(s, 6), " (z from ", signif(z[[1]], 4), " to ",
      signif(z[[length(z)]], 4), ")"))
  }
  grid
}

.RootPrior <- function(rootPrior, Q, rates, removal = 0) {
  if (is.numeric(rootPrior)) {
    return(rootPrior / sum(rootPrior))
  }
  switch(rootPrior,
         equilibrium = TempoEquilibrium(
           Q, rates[["lambda"]], rates[["mu"]] + removal * rates[["psi"]])$p,
         stationary = TempoEquilibrium(Q)$p,
         uniform = rep(1 / nrow(Q), nrow(Q)))
}

#' Marginal dCET tree likelihood
#'
#' Exact tempo-marginal likelihood of a fixed time tree under dCET, with
#' extant sampling, fossil tips, sampled ancestors and fossil sampling.
#' The backward equations for \eqn{E} and \eqn{D} (spec equations 2.1 and 3.1)
#' are integrated jointly along each branch with a stiff solver, and combined
#' at nodes by the SSE pruning recursion (spec section 3.4).
#'
#' @param tree A [`TempoTree`][TempoTree()], or a tree that it accepts.
#' @param par Named list or numeric vector of parameters: `lambda`, `mu`,
#' `theta`, `s`, and optionally `psi` (default 0).
#' @param model A [`DCETModel`][DCETModel()].
#' @param character Optional vector giving the state (`0` to `nState - 1`, or
#' `NA` if unknown) of one discrete character at each tip.
#' The likelihood is then the exact joint likelihood of tree and character,
#' by pruning on the product space of tempo bins and character states, whose
#' generator is \eqn{Q \otimes I + \mathrm{diag}(c e^{\gamma x}) \otimes
#' Q_{Mk}} (spec section 10, rung 4b), with parameter `rate` (\eqn{c}) taken
#' from `par` and a uniform root state.
#' Several characters cannot be scored this way, because they share the tempo
#' path.
#' @param nState Integer giving the number of character states.
#' @param rtol,atol Numerics giving the tolerances of the stiff solver.
#' Within a branch, \eqn{D} is rescaled to maximum 1 whenever its maximum
#' falls below `min(atol / rtol, 0.01)`, so that its error is controlled
#' relative to its size however far it decays along the branch.
#' @inheritParams TempoEngine
#' @returns `TreeLikelihood()` returns the natural logarithm of the
#' likelihood.
#' @examples
#' tree <- structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
#'                        edge.length = c(1, 2, 2, 3), tip.label = c("a", "b", "c"),
#'                        Nnode = 2), class = "phylo")
#' TreeLikelihood(tree, list(lambda = 0.5, mu = 0.2, theta = 0.1, s = 1),
#'                DCETModel(nBin = 11, zRange = c(-2, 2)))
#' @family dCET inference
#' @export
TreeLikelihood <- function(tree, par, model = DCETModel(), character = NULL,
                           nState = 2L, rtol = 1e-10, atol = 1e-14,
                           engine = getOption("EvoTempo.engine", "cpp")) {
  old <- options(EvoTempo.engine = TempoEngine(engine))
  on.exit(options(old))
  tree <- TempoTree(tree)
  par <- as.list(par)
  set <- .Setup(par, model)
  if (is.null(character)) {
    return(.PruneTree(tree, set[["Q"]], set[["lambda"]], set[["mu"]],
                      set[["psi"]], model[["rho"]], model[["removal"]],
                      set[["prior"]], model[["condition"]], model[["joint"]],
                      model[["start"]], rtol, atol))
  }
  if (length(character) != tree[["nTip"]]) {
    stop("`character` needs one state per tip")
  }
  nBin <- nrow(set[["Q"]])
  mk <- matrix(1 / (nState - 1), nState, nState)
  diag(mk) <- -1
  clock <- par[["rate"]] * exp(model[["gamma"]] * set[["grid"]][["x"]])
  joint <- kronecker(set[["Q"]], diag(nState)) + kronecker(diag(clock), mk)
  Expand <- function(v) rep(v, each = nState)
  mask <- matrix(1, tree[["nTip"]], nState)
  known <- !is.na(character)
  mask[known, ] <- 0
  mask[cbind(which(known), character[known] + 1L)] <- 1
  .PruneTree(tree, joint, Expand(set[["lambda"]]), Expand(set[["mu"]]),
             Expand(set[["psi"]]), model[["rho"]], model[["removal"]],
             Expand(set[["prior"]]) / nState, model[["condition"]],
             model[["joint"]], model[["start"]], rtol, atol,
             tipMask = mask[, rep(seq_len(nState), nBin), drop = FALSE])
}

# Whether the tree is possible under the conditioning: with extant (crown)
# conditioning each root daughter, or with an origin the tree, needs a
# sampled extant descendant
.Compatible <- function(tree, condition, origin = FALSE) {
  if (condition != "extant") {
    return(TRUE)
  }
  extant <- which(tree[["tipType"]] == "extant")
  if (origin) {
    return(length(extant) > 0)
  }
  root <- tree[["root"]]
  # Child of the root above each extant tip
  top <- vapply(extant, function(v) {
    while (tree[["parent"]][[v]] != root) {
      v <- tree[["parent"]][[v]]
    }
    v
  }, 0)
  all(tree[["kids"]][root - tree[["nTip"]], ] %in% top)
}

# Exact pruning for arbitrary generator `Q` and per-bin rates
.PruneTree <- function(tree, Q, lambda, mu, psi, rho, removal, prior,
                       condition, joint, start, rtol = 1e-10, atol = 1e-14,
                       tipMask = NULL) {
  nBin <- nrow(Q)
  lambda <- rep_len(lambda, nBin)
  mu <- rep_len(mu, nBin)
  psi <- rep_len(psi, nBin)
  nTip <- tree[["nTip"]]
  age <- tree[["age"]]
  origin <- start == "origin"
  if (origin && !(tree[["stem"]] > 0)) {
    stop("`start = \"origin\"` needs a tree with a positive root edge")
  }
  if (tree[["sampled"]][tree[["root"]] - nTip] && !origin) {
    stop("The root cannot bear a sampled ancestor unless `start = \"origin\"`")
  }
  if (any(tree[["tipType"]] != "extant") && !all(psi > 0)) {
    stop("Fossil tips and sampled ancestors need `psi > 0`")
  }
  if (!.Compatible(tree, condition, origin)) {
    return(-Inf)
  }
  if (.UseCpp()) {
    return(.PruneTreeCpp(tree, Q, lambda, mu, psi, rho, removal, prior, condition,
                         joint, origin, rtol, atol, tipMask))
  }
  topAge <- age[tree[["root"]]] + if (origin) tree[["stem"]] else 0
  sorted <- sort(unique(c(age, topAge)))
  eAt <- ExtinctionProbability(sorted, Q, lambda, mu, psi, rho, rtol, atol)
  E <- function(a) eAt[match(a, sorted), ]
  D <- matrix(0, tree[["nTip"]] + tree[["nNode"]], nBin)
  logScale <- 0
  tipType <- tree[["tipType"]]
  D[which(tipType == "extant"), ] <- rho
  for (f in which(tipType == "fossil")) {
    D[f, ] <- psi * (removal + (1 - removal) * E(age[[f]]))
  }
  if (!is.null(tipMask)) {
    D[seq_len(nTip), ] <- D[seq_len(nTip), ] * tipMask
  }
  sigma <- lambda + mu + psi
  # D on the branch above v at toAge, scaled by exp(-attr(, "logScale"))
  Branch <- function(v, toAge) {
    .BranchODE(D[v, ], E(age[[v]]), toAge - age[[v]], Q, lambda, mu, sigma,
               rtol, atol)
  }
  for (v in tree[["postorder"]]) {
    kids <- tree[["kids"]][v - nTip, ]
    if (tree[["sampled"]][v - nTip]) {
      isSA <- kids <= nTip & tipType[pmin(kids, nTip)] == "ancestor"
      b1 <- Branch(kids[!isSA], age[[v]])
      shift <- attr(b1, "logScale")
      value <- psi * (1 - removal) * as.vector(b1) *
        (if (is.null(tipMask)) 1 else tipMask[kids[isSA], ])
    } else {
      b1 <- Branch(kids[[1]], age[[v]])
      b2 <- Branch(kids[[2]], age[[v]])
      shift <- attr(b1, "logScale") + attr(b2, "logScale")
      value <- as.vector(b1) * as.vector(b2) *
        (if (v == tree[["root"]] && !origin) 1 else lambda)
    }
    scale <- max(value)
    if (!(scale > 0)) {
      return(-Inf)
    }
    D[v, ] <- value / scale
    logScale <- logScale + shift + log(scale)
  }
  top <- D[tree[["root"]], ]
  if (origin) {
    b1 <- Branch(tree[["root"]], topAge)
    top <- as.vector(b1)
    logScale <- logScale + attr(b1, "logScale")
  }
  survive <- if (condition == "none") {
    rep(1, nBin)
  } else {
    pr <- if (condition == "extant") {
      1 - ExtinctionProbability(topAge, Q, lambda, mu + removal * psi, 0, rho,
                                rtol, atol)[1, ]
    } else {
      1 - E(topAge)
    }
    if (origin) pr else pr * pr
  }
  if (joint) {
    total <- sum(prior * top / survive)
    if (!isTRUE(total > 0)) return(-Inf)
    log(total) + logScale
  } else {
    num <- sum(prior * top)
    denom <- sum(prior * survive)
    if (!isTRUE(num > 0) || !isTRUE(denom > 0)) return(-Inf)
    log(num) + logScale - log(denom)
  }
}

# Integrate (E, D) jointly over age span `span` from D0, E0.
# Returns D scaled by exp(-logScale), with attribute `logScale`.
# D is linear and homogeneous, so it can be rescaled within the branch (#90):
# below max D = `floorD` the error weight atol + rtol |D| would be dominated by
# atol.  A branch whose D falls below floorD is solved again, stopping whenever
# max D falls to floorD and restarting from D / max D (PruneTreeCpp() rescales
# at the end of each solver step instead).  Solving first without the stop
# keeps ordinary branches as fast as before.  A D that dips below floorD and
# recovers (which needs 2 lambda E > sigma late on the branch) ends above
# floorD, so the first solve also records the smallest max D at which the
# solver evaluated the derivative: every step's end is among those points.
.BranchODE <- function(D0, E0, span, Q, lambda, mu, sigma, rtol, atol) {
  scale <- max(D0)
  if (span <= 0 || !(scale > 0)) {
    return(structure(D0, logScale = 0))
  }
  nBin <- length(D0)
  eIdx <- seq_len(nBin)
  dIdx <- nBin + eIdx
  floorD <- min(atol / rtol, 1e-2)
  low <- Inf  # Smallest max D at which Func() was evaluated
  Func <- function(t, y, p) {
    e <- y[eIdx]
    d <- y[dIdx]
    low <<- min(low, max(d))
    g <- 2 * lambda * e - sigma
    list(c(mu - sigma * e + lambda * e * e + as.vector(Q %*% e),
           g * d + as.vector(Q %*% d)))
  }
  Jac <- function(t, y, p) {
    e <- y[eIdx]
    jac <- matrix(0, 2 * nBin, 2 * nBin)
    g <- 2 * lambda * e - sigma
    jac[eIdx, eIdx] <- .AddDiag(Q, g)
    jac[dIdx, dIdx] <- .AddDiag(Q, g)
    jac[cbind(dIdx, eIdx)] <- 2 * lambda * y[dIdx]
    jac
  }
  y0 <- c(E0, D0 / scale)
  Solve <- function(y, span, rootfunc = NULL) {
    sol <- lsode(y, c(0, span), Func, parms = NULL, jacfunc = Jac,
                 jactype = "fullusr", rootfunc = rootfunc, rtol = rtol,
                 atol = atol, maxsteps = 1e6)
    if (attr(sol, "istate")[[1]] < 0) {
      stop(.kSolverFailed)  # nocov
    }
    sol
  }
  sol <- Solve(y0, span)
  y <- unname(sol[nrow(sol), -1L])
  if (low >= floorD && max(y[dIdx]) >= floorD) {
    return(structure(pmax(y[dIdx], 0), logScale = log(scale)))
  }
  y <- y0
  logScale <- log(scale)
  repeat {
    sol <- Solve(y, span, function(t, y, p) max(y[dIdx]) - floorD)
    end <- nrow(sol)
    y <- unname(sol[end, -1L])
    span <- span - sol[end, 1L]
    if (is.null(attr(sol, "troot")) || !(span > 0)) {
      break
    }
    top <- max(y[dIdx])
    y[dIdx] <- y[dIdx] / top
    logScale <- logScale + log(top)
  }
  structure(pmax(y[dIdx], 0), logScale = logScale)
}

#' Constant-rate fossilized birth-death tree likelihood
#'
#' Closed-form likelihood of a time tree under the constant-rate fossilized
#' birth-death process (Stadler 2010; Gavryushkina et al. 2014), in the same
#' labelling and conditioning conventions as [TreeLikelihood()].
#' The dCET likelihood with `beta = 0` and `delta = 0` equals this for any
#' tempo generator (spec section 7.2).
#'
#' Each branch from age \eqn{\tau_c} to \eqn{\tau_p} contributes
#' \eqn{q(\tau_c) / q(\tau_p)}, with
#' \eqn{q(t) = 2(1 - c_2^2) + e^{-c_1 t}(1 - c_2)^2 + e^{c_1 t}(1 + c_2)^2}.
#' With `rho = 0`, a tree without extant tips (a sampling window that ends
#' before the present) has a finite likelihood, and one with an extant tip a
#' likelihood of zero.
#'
#' @inheritParams TreeLikelihood
#' @inheritParams FBDExtinction
#' @inheritParams DCETModel
#' @returns `FBDTreeLikelihood()` returns the natural logarithm of the
#' likelihood.
#' @references
#' Gavryushkina A, Welch D, Stadler T, Drummond AJ (2014). Bayesian inference
#' of sampled ancestor trees for epidemiology and fossil calibration. PLoS
#' Computational Biology 10:e1003919. \doi{10.1371/journal.pcbi.1003919}
#' @examples
#' tree <- structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
#'                        edge.length = c(1, 2, 2, 3), tip.label = c("a", "b", "c"),
#'                        Nnode = 2), class = "phylo")
#' FBDTreeLikelihood(tree, lambda = 0.5, mu = 0.2)
#' @family dCET inference
#' @export
FBDTreeLikelihood <- function(tree, lambda, mu, psi = 0, rho = 1, removal = 0,
                              condition = c("extant", "survival", "none"),
                              start = c("root", "origin")) {
  tree <- TempoTree(tree)
  condition <- match.arg(condition)
  origin <- match.arg(start) == "origin"
  if (!.Compatible(tree, condition, origin)) {
    return(-Inf)
  }
  nTip <- tree[["nTip"]]
  age <- tree[["age"]]
  tipType <- tree[["tipType"]]
  nExtant <- sum(tipType == "extant")
  if (nExtant && rho == 0) {
    return(-Inf)
  }
  LogQ <- function(t) {
    c1 <- sqrt((lambda - mu - psi)^2 + 4 * lambda * psi)
    c2 <- -(lambda - mu - 2 * lambda * rho - psi) / c1
    log(2 * (1 - c2^2) + exp(-c1 * t) * (1 - c2)^2 + exp(c1 * t) * (1 + c2)^2)
  }
  child <- which(!is.na(tree[["parent"]]) &
                   !(seq_along(age) <= nTip & c(tipType, character(tree[["nNode"]])) == "ancestor"))
  root <- tree[["root"]]
  topAge <- age[[root]] + if (origin) tree[["stem"]] else 0
  branches <- sum(LogQ(age[child]) - LogQ(age[tree[["parent"]][child]])) +
    if (origin) LogQ(age[[root]]) - LogQ(topAge) else 0
  fossil <- age[seq_len(nTip)][tipType == "fossil"]
  nBif <- sum(!tree[["sampled"]]) - if (origin) 0 else 1
  survive <- switch(condition,
                    none = 1,
                    extant = 1 - FBDExtinction(topAge, lambda, mu + removal * psi, 0, rho),
                    survival = 1 - FBDExtinction(topAge, lambda, mu, psi, rho))
  branches + nBif * log(lambda) +
    # No extant tip, no rho factor: rho = 0 is then allowed (#90)
    (if (nExtant) nExtant * log(rho) else 0) +
    sum(log(psi * (removal + (1 - removal) *
                     FBDExtinction(fossil, lambda, mu, psi, rho)))) +
    (if (any(tipType == "ancestor")) {
      sum(tipType == "ancestor") * log(psi * (1 - removal))
    } else {
      0
    }) -
    (if (condition == "none") 0 else if (origin) log(survive) else 2 * log(survive))
}
