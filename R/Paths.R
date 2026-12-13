# Tempo paths on a fixed time tree: exact augmented density, and proposals
# from a model whose E is frozen on time slices (spec section 8).
#
# A path on the branch above node v is list(t, k): jump ages `t` (decreasing,
# strictly inside the branch) and bins `k` (length(t) + 1), with k[1] the bin
# of the parent node and k[length(k)] that of v.

# E and G = integral of E, on an age grid including `extra`, with derivatives
# for cubic Hermite interpolation
.EGrid <- function(Q, lambda, mu, psi, rho, maxAge, extra = numeric(0),
                   rtol = 1e-10, atol = 1e-14) {
  nBin <- nrow(Q)
  ages <- sort(unique(c(seq(0, maxAge, length.out = 401),
                        maxAge * 10^seq(-6, 0, length.out = 61), extra)))
  if (.UseCpp()) {
    eg <- .SolverInfeasible(
      .EGridCpp(ages, Q, lambda, mu, psi, rho, rtol, atol)
    )
    return(c(list(ages = ages), eg))
  }
  sigma <- lambda + mu + psi
  Rhs <- function(e) mu - sigma * e + lambda * e * e + as.vector(Q %*% e)
  eIdx <- seq_len(nBin)
  out <- .SolverInfeasible(.Integrate(
    c(rep(1 - rho, nBin), numeric(nBin)), ages,
    function(t, y) c(Rhs(y[eIdx]), y[eIdx]),
    function(t, y) {
      jac <- matrix(0, 2 * nBin, 2 * nBin)
      jac[eIdx, eIdx] <- .AddDiag(Q, 2 * lambda * y[eIdx] - sigma)
      jac[cbind(nBin + eIdx, eIdx)] <- 1
      jac
    },
    rtol, atol
  ))
  E <- out[, eIdx, drop = FALSE]
  list(ages = ages, E = E, G = out[, nBin + eIdx, drop = FALSE],
       dE = t(apply(E, 1, Rhs)))
}

# Interpolated E or G at ages `at` in bins `bin`
.Hermite <- function(eg, at, bin, value = "G") {
  ages <- eg[["ages"]]
  i <- findInterval(at, ages, all.inside = TRUE)
  h <- ages[i + 1L] - ages[i]
  u <- (at - ages[i]) / h
  if (value == "G") {
    y <- eg[["G"]]
    dy <- eg[["E"]]
  } else {
    y <- eg[["E"]]
    dy <- eg[["dE"]]
  }
  i0 <- cbind(i, bin)
  i1 <- cbind(i + 1L, bin)
  u2 <- u * u
  u3 <- u2 * u
  (2 * u3 - 3 * u2 + 1) * y[i0] + (u3 - 2 * u2 + u) * h * dy[i0] +
    (3 * u2 - 2 * u3) * y[i1] + (u3 - u2) * h * dy[i1]
}

.EVector <- function(eg, at) {
  nBin <- ncol(eg[["E"]])
  .Hermite(eg, rep(at, nBin), seq_len(nBin), "E")
}

# Whether the paths start at an origin above the root, with a path on the
# stem (`start = "origin"`; set by .ForModel())
.Origin <- function(tree) {
  isTRUE(tree[["origin"]])
}

# The tree as the samplers use it under `model`: with `start = "origin"`, the
# root edge (`stem`) carries a path from the origin, whose bin is stored as
# element nTip + nNode + 1 of the bin vector
.ForModel <- function(tree, model) {
  origin <- model[["start"]] == "origin"
  if (origin) {
    if (!(tree[["stem"]] > 0)) {
      stop("`start = \"origin\"` needs a tree with a positive root edge")
    }
    if (tree[["sampled"]][tree[["root"]] - tree[["nTip"]]]) {
      stop("The samplers do not support a sampled ancestor at the root")
    }
  }
  tree[["origin"]] <- if (origin) TRUE
  tree
}

# Age at which the process starts: the origin, or the root
.StartAge <- function(tree) {
  tree[["age"]][[tree[["root"]]]] + if (.Origin(tree)) tree[["stem"]] else 0
}

# Age of the top of the branch above each node in `v`: its parent's, or for
# the root (with an origin) the origin's
.TopAge <- function(tree, v) {
  root <- tree[["root"]]
  top <- tree[["age"]][tree[["parent"]][v]]
  top[v == root] <- tree[["age"]][[root]] + tree[["stem"]]
  top
}

# Bin at the top of the branch above node v: its parent's, or for the root
# the origin bin
.TopBin <- function(tree, bin, v) {
  if (v == tree[["root"]]) {
    bin[[tree[["nTip"]] + tree[["nNode"]] + 1L]]
  } else {
    bin[[tree[["parent"]][[v]]]]
  }
}

# Model quantities at parameters `par`, for the augmented density
.Precompute <- function(tree, par, model) {
  set <- .Setup(par, model)
  Q <- set[["Q"]]
  nBin <- nrow(Q)
  rho <- model[["rho"]]
  removal <- model[["removal"]]
  rootAge <- .StartAge(tree)
  # Conditioning on both root daughters, or on the single stem lineage
  power <- if (.Origin(tree)) 1 else 2
  eg <- .EGrid(Q, set[["lambda"]], set[["mu"]], set[["psi"]], rho, rootAge,
               tree[["age"]])
  set[["eg"]] <- eg
  set[["joint"]] <- model[["joint"]]
  set[["condition"]] <- model[["condition"]]
  set[["removal"]] <- removal
  set[["rho"]] <- rho
  set[["sigma"]] <- set[["lambda"]] + set[["mu"]] + set[["psi"]]
  set[["survive"]] <- switch(
    model[["condition"]],
    none = rep(1, nBin),
    extant = if (all(set[["psi"]] == 0)) {
      (1 - .EVector(eg, rootAge))^power
    } else {
      eRoot <- .SolverInfeasible(ExtinctionProbability(
        rootAge, Q, set[["lambda"]], set[["mu"]] + removal * set[["psi"]], 0,
        rho
      ))
      (1 - eRoot[1, ])^power
    },
    survival = (1 - .EVector(eg, rootAge))^power
  )
  set[["key"]] <- .SetKey(tree, par)
  set
}

# What a set from .Precompute() depends on besides the model: the parameters
# that enter E and the generator (not `rate`), the node ages, which are
# points of the E grid, and the start age.  Equal keys mean identical sets.
.SetKey <- function(tree, par) {
  list(par = vapply(c("lambda", "mu", "psi", "theta", "s"), function(p) {
    if (is.null(par[[p]])) 0 else as.numeric(par[[p]])
  }, 0), age = tree[["age"]], start = .StartAge(tree))
}

# Whether `set` is the set of `tree` at parameters `par`
.SameSet <- function(set, tree, par) {
  identical(set[["key"]], .SetKey(tree, par))
}

# Frozen-E slices: symmetrized generator Q + diag(g) per slice, and its
# eigenpairs, from which the slice kernels are applied.  `which` selects the
# slices to compute (the others are NULL): a proposal that is likely to be
# rejected needs only those that its branches cross, and .CompleteSlices()
# adds the rest if it is accepted.
# (R130-5: builds bounds and a fresh slice list, then fills `which`. Discards
# any `set$slices` already present: callers that add slices incrementally to
# an existing set should call .CompleteSlices() / .FillSlices() directly.)
.AddSlices <- function(tree, set, nSlice, which = seq_len(nSlice)) {
  Q <- set[["Q"]]
  nBin <- nrow(Q)
  lower <- seq_len(nBin - 1L)
  up <- Q[cbind(lower, lower + 1L)]
  down <- Q[cbind(lower + 1L, lower)]
  logPi <- c(0, cumsum(log(up) - log(down)))
  set[["halfPi"]] <- exp((logPi - max(logPi)) / 2)
  bounds <- seq(0, .StartAge(tree), length.out = nSlice + 1L)
  set[["bounds"]] <- bounds
  set[["slices"]] <- vector("list", nSlice)
  .FillSlices(set, which)
}

# Compute the slices `which` of a set with bounds
.FillSlices <- function(set, which) {
  Q <- set[["Q"]]
  nBin <- nrow(Q)
  lower <- seq_len(nBin - 1L)
  off <- sqrt(Q[cbind(lower, lower + 1L)] * Q[cbind(lower + 1L, lower)])
  bounds <- set[["bounds"]]
  if (.UseCpp()) {
    new <- .SlicesCpp(set, (bounds[-1] + bounds[-length(bounds)]) / 2, off,
                      as.integer(which))
    set[["slices"]][which] <- new[which]
    return(set)
  }
  set[["slices"]][which] <- lapply(which, function(s) {
    eBar <- .EVector(set[["eg"]], (bounds[s] + bounds[s + 1L]) / 2)
    sym <- diag(diag(Q) + 2 * set[["lambda"]] * eBar - set[["sigma"]])
    sym[cbind(lower, lower + 1L)] <- off
    sym[cbind(lower + 1L, lower)] <- off
    eig <- eigen(sym, symmetric = TRUE)
    list(eBar = eBar, values = eig[["values"]], vectors = eig[["vectors"]])
  })
  set
}

# The slices of `set` that have not been computed
.MissingSlices <- function(set) {
  which(vapply(set[["slices"]], is.null, NA))
}

# Compute the slices of `set` that .AddSlices(which = ) left out
.CompleteSlices <- function(set) {
  missing <- .MissingSlices(set)
  if (length(missing)) .FillSlices(set, missing) else set
}

# Edges (old to young) and slice indices of the pieces of the branch above v,
# for slices with bounds `bounds`
.PieceBounds <- function(tree, bounds, v) {
  top <- .TopAge(tree, v)
  bottom <- tree[["age"]][[v]]
  inside <- bounds[bounds > bottom + 1e-12 & bounds < top - 1e-12]
  edges <- c(top, rev(inside), bottom)
  mids <- (edges[-1] + edges[-length(edges)]) / 2
  list(edges = edges, slice = pmin(findInterval(mids, bounds), length(bounds) - 1L))
}

# Slices that the branches above `nodes` overlap, when the start age of `tree`
# is cut into nSlice slices.  The ends of each branch are moved out by more
# than the tolerance of .Pieces(), so that the slice of any point of the
# branch is included.
.BranchSlices <- function(tree, nSlice, nodes) {
  bounds <- seq(0, .StartAge(tree), length.out = nSlice + 1L)
  Clamp <- function(i) min(max(i, 1L), nSlice)
  sort(unique(unlist(lapply(nodes, function(v) {
    seq(Clamp(findInterval(tree[["age"]][[v]] - 1e-9, bounds)),
        Clamp(findInterval(.TopAge(tree, v) + 1e-9, bounds)))
  }))))
}

# Slice `s` of `set`, which must have been computed
.Slice <- function(set, s) {
  sl <- set[["slices"]][[s]]
  if (is.null(sl)) {
    stop("Slice ", s, " has not been computed")
  }
  sl
}

# Frozen transfer matrix of slice `s` over `span`,
#   M = (V diag(exp(values span)) V^T) o outer(1 / halfPi, halfPi).
# For tests only: the kernels never form it, but apply it from the eigenpairs
# of the slice in O(K^2), through .SliceRow(), .SliceCol(), .SliceMatVec()
# and .SliceVecMat().
.SliceExp <- function(set, s, span) {
  if (.UseCpp()) {
    return(.SliceExpCpp(set, s, span))
  }
  sl <- .Slice(set, s)
  hp <- set[["halfPi"]]
  v <- sl[["vectors"]]
  (v %*% (exp(sl[["values"]] * span) * t(v))) * outer(1 / hp, hp)
}

# Row `i` of the transfer matrix of slice `s` over `span`: the law of the bin
# at the young end given bin `i` at the old end (times the frozen weight)
.SliceRow <- function(set, s, span, i) {
  if (.UseCpp()) {
    return(.SliceRowCpp(set, s, span, i))
  }
  .CheckBin1(i)
  .CheckBins(i, nrow(set[["Q"]]))
  sl <- .Slice(set, s)
  hp <- set[["halfPi"]]
  v <- sl[["vectors"]]
  as.vector(v %*% (exp(sl[["values"]] * span) * v[i, ])) * ((1 / hp[[i]]) * hp)
}

# Column `j` of the transfer matrix of slice `s` over `span`
.SliceCol <- function(set, s, span, j) {
  if (.UseCpp()) {
    return(.SliceColCpp(set, s, span, j))
  }
  .CheckBin1(j)
  .CheckBins(j, nrow(set[["Q"]]))
  sl <- .Slice(set, s)
  hp <- set[["halfPi"]]
  v <- sl[["vectors"]]
  as.vector(v %*% (exp(sl[["values"]] * span) * v[j, ])) * ((1 / hp) * hp[[j]])
}

# M b: a backward step across slice `s` over `span`
.SliceMatVec <- function(set, s, span, b) {
  if (.UseCpp()) {
    return(.SliceMatVecCpp(set, s, span, b))
  }
  sl <- .Slice(set, s)
  hp <- set[["halfPi"]]
  v <- sl[["vectors"]]
  as.vector(v %*% (exp(sl[["values"]] * span) * crossprod(v, hp * b))) / hp
}

# a M: a forward step across slice `s` over `span`
.SliceVecMat <- function(set, s, span, a) {
  if (.UseCpp()) {
    return(.SliceVecMatCpp(set, s, span, a))
  }
  sl <- .Slice(set, s)
  hp <- set[["halfPi"]]
  v <- sl[["vectors"]]
  hp * as.vector(v %*% (exp(sl[["values"]] * span) * crossprod(v, a / hp)))
}

.TipValues <- function(tree, set) {
  rho <- set[["rho"]]
  removal <- set[["removal"]]
  nBin <- nrow(set[["Q"]])
  out <- matrix(0, tree[["nTip"]], nBin)
  for (i in seq_len(tree[["nTip"]])) {
    out[i, ] <- switch(
      tree[["tipType"]][[i]],
      extant = rho,
      fossil = set[["psi"]] * (removal + (1 - removal) *
                                 .EVector(set[["eg"]], tree[["age"]][[i]])),
      ancestor = 0
    )
  }
  out
}

# Branches carrying paths: every non-root node except sampled-ancestor tips,
# and the root when the stem starts at an origin
.PathNodes <- function(tree) {
  nAll <- tree[["nTip"]] + tree[["nNode"]]
  v <- seq_len(nAll)
  v[(!is.na(tree[["parent"]]) | (.Origin(tree) & v == tree[["root"]])) &
      !(v <= tree[["nTip"]] & c(tree[["tipType"]] == "ancestor",
                                logical(tree[["nNode"]])))]
}

# Pieces of the branch above v: boundaries (old to young) and the index of
# the slice that each piece lies in.  A piece's transfer matrix is that of its
# slice over its span, applied through .SliceRow() and its companions.
.Pieces <- function(tree, set, v) {
  if (.UseCpp()) {
    return(.PiecesCpp(tree, set, v))
  }
  .PieceBounds(tree, set[["bounds"]], v)
}

# Backward messages of the branch with pieces `pc` at its piece boundaries,
# old to young, each scaled to a maximum of 1: from the message `bottom` at
# its young end, or from the fixed bin `end` there.  `logScale` is increased
# by the logs of the scales.
.Backward <- function(set, pc, bottom = NULL, end = NULL, logScale = 0) {
  slice <- pc[["slice"]]
  edges <- pc[["edges"]]
  m <- length(slice)
  beta <- vector("list", m + 1L)
  beta[[m + 1L]] <- if (is.null(end)) {
    bottom
  } else {
    replace(numeric(nrow(set[["Q"]])), end, 1)
  }
  for (j in rev(seq_len(m))) {
    span <- edges[[j]] - edges[[j + 1L]]
    x <- if (j == m && !is.null(end)) {
      .SliceCol(set, slice[[j]], span, end)
    } else {
      .SliceMatVec(set, slice[[j]], span, beta[[j + 1L]])
    }
    top <- max(x)
    beta[[j]] <- x / top
    logScale <- logScale + log(top)
  }
  list(beta = beta, logScale = logScale)
}

# Postorder frozen messages (the upward pass): D at each node, and per branch
# its pieces and the backward message at each piece boundary; log of the
# frozen likelihood.  With an origin, `top` is the message at the origin.
#
# Only the whole-tree draws (.SampleTree(), .SampleClade() below an internal
# node) and .FrozenLikelihood() read the messages, so TempoMCMC() computes
# them where a `tree` or `joint` move needs them, and keeps them in `st$msg`
# for as long as the tree and the frozen model stay the same.
.Messages <- function(tree, set) {
  if (.UseCpp()) {
    return(.MessagesCpp(tree, set))
  }
  nTip <- tree[["nTip"]]
  nAll <- nTip + tree[["nNode"]]
  nBin <- nrow(set[["Q"]])
  D <- matrix(0, nAll, nBin)
  D[seq_len(nTip), ] <- .TipValues(tree, set)
  pieces <- vector("list", nAll)
  beta <- vector("list", nAll)
  logScale <- 0
  removal <- set[["removal"]]
  origin <- .Origin(tree)
  Up <- function(v) {
    pc <- .Pieces(tree, set, v)
    back <- .Backward(set, pc, D[v, ], logScale = logScale)
    logScale <<- back[["logScale"]]
    pieces[[v]] <<- pc
    beta[[v]] <<- back[["beta"]]
    back[["beta"]][[1]]
  }
  for (v in tree[["postorder"]]) {
    kids <- tree[["kids"]][v - nTip, ]
    if (tree[["sampled"]][v - nTip]) {
      cont <- kids[!(kids <= nTip & tree[["tipType"]][pmin(kids, nTip)] == "ancestor")]
      value <- set[["psi"]] * (1 - removal) * Up(cont)
    } else {
      value <- Up(kids[[1]]) * Up(kids[[2]]) *
        (if (v == tree[["root"]] && !origin) 1 else set[["lambda"]])
    }
    D[v, ] <- value / max(value)
    logScale <- logScale + log(max(value))
  }
  top <- if (origin) Up(tree[["root"]])
  out <- list(D = D, pieces = pieces, beta = beta, logScale = logScale)
  if (origin) {
    out[["top"]] <- top
  }
  out
}

# Frozen message at the start: at the origin, or at the root
.StartMessage <- function(tree, msg) {
  if (.Origin(tree)) msg[["top"]] else msg[["D"]][tree[["root"]], ]
}

# Frozen likelihood (for testing the importance identity)
.FrozenLikelihood <- function(tree, set, msg, joint = FALSE) {
  top <- .StartMessage(tree, msg)
  prior <- set[["prior"]]
  if (joint) {
    total <- sum(prior * top / set[["survive"]])
    if (!isTRUE(total > 0)) return(-Inf)
    log(total) + msg[["logScale"]]
  } else {
    num <- sum(prior * top)
    denom <- sum(prior * set[["survive"]])
    if (!isTRUE(num > 0) || !isTRUE(denom > 0)) return(-Inf)
    log(num) + msg[["logScale"]] - log(denom)
  }
}

# Signal a proposal that cannot be drawn numerically; callers reject it
.Infeasible <- function(message = "Infeasible bridge") {
  stop(structure(class = c("infeasibleProposal", "error", "condition"),
                 list(message = message, call = NULL)))
}

# A failed stiff solve as an infeasible proposal; other errors pass unchanged
.SolverInfeasible <- function(expr) {
  tryCatch(expr, error = function(e) {
    if (identical(conditionMessage(e), "ODE solver failed")) {
      .Infeasible(conditionMessage(e))
    }
    stop(e)
  })
}

# One draw from weights `w` (negative round-off treated as zero)
.Sample1 <- function(w) {
  cw <- cumsum(pmax(w, 0))
  total <- cw[[length(cw)]]
  if (!is.finite(total) || !(total > 0)) {
    # Weights underflow when fixed end bins cannot be connected numerically
    .Infeasible("No positive finite weight to sample from")
  }
  min(findInterval(stats::runif(1) * total, cw) + 1L, length(w))
}

# Endpoint-conditioned path under the frozen generator of a slice, over
# `span`, from bin i to bin j, by direct sampling (Hobolth & Stone 2009) on
# the symmetrized eigendecomposition.  Jump times are measured forward from
# the old end.
#
# Each per-neighbour weight is a spectral sum
#   w_c = Q[a, c] * hp[j] / hp[c] * sum_k V[c, k] V[j, k] J_k,
# where V is orthonormal (|V[c, k]|, |V[j, k]| <= 1) so the bare spectral sum
#   S_c = sum_k V[c, k] V[j, k] J_k
# carries absolute round-off of order K * eps * max_k |J_k|.  A bare sum below
# that floor is noise of indeterminate sign; feasibility based on
# `sum(pmax(w, 0))` would otherwise accept positive-sign noise as a real
# weight (#136), so we treat any bare sum with |S_c| <= tau * max_k |J_k| as
# exactly zero, where tau = kBridgeSpectralFloorFactor * K * .Machine$double.eps.
# The factor was 100 in an earlier revision.  Measured bare-sum round-off, in
# units of K * eps * max_k |J_k|: at most 0.0115 over 1080 K = 51 slices
# from six resumed production chains (200-bit reference), and up to 0.17 on
# the K = 11 test fixture.  A sweep of 3.1 million bridge calls on those
# chains found factor 100 discarding real signal (up to 24% of the kept mass
# at one hop in a Hymenoptera (1,1) chain).  Factor 4 is 23x the largest
# measured round-off and still comfortably rejects below-floor noise.  Shared with the C++ engine (see `src/paths.cpp`).
.kBridgeSpectralFloorFactor <- 4
.Bridge <- function(set, s, span, i, j) {
  if (.UseCpp()) {
    return(.CheckInfeasible(.BridgeCpp(set, s, span, i, j)))
  }
  .CheckBin1(i, j)
  .CheckBins(c(i, j), nrow(set[["Q"]]))
  sl <- set[["slices"]][[s]]
  if (is.null(sl)) {
    stop("Slice ", s, " has not been computed")
  }
  lam <- sl[["values"]]
  V <- sl[["vectors"]]
  hp <- set[["halfPi"]]
  Q <- set[["Q"]]
  K <- length(lam)
  tauFactor <- .kBridgeSpectralFloorFactor * K * .Machine$double.eps
  diagG <- diag(Q) + (2 * set[["lambda"]] * sl[["eBar"]] - set[["sigma"]])
  times <- numeric(0)
  bins <- i
  a <- i
  now <- 0
  repeat {
    remain <- span - now
    gaa <- diagG[[a]]
    rateDiff <- gaa - lam
    # Integral over [0, tau] of exp(gaa u + lam (remain - u)), per eigenvalue
    J <- function(tau) {
      ifelse(rateDiff > 0,
             exp(gaa * tau + lam * (remain - tau)) * -expm1(-rateDiff * tau) / rateDiff,
             ifelse(rateDiff < 0,
                    exp(lam * remain) * -expm1(rateDiff * tau) / -rateDiff,
                    tau * exp(lam * remain)))
    }
    nbr <- which(Q[a, ] > 0)
    coef <- lapply(nbr, function(c) Q[a, c] * hp[[j]] / hp[[c]] * V[c, ] * V[j, ])
    jAll <- J(remain)
    jScale <- max(abs(jAll))
    # Spectral sums below the round-off floor are indistinguishable from zero
    bareSum <- vapply(nbr, function(c) sum(V[c, ] * V[j, ] * jAll), 0)
    full <- vapply(seq_along(coef), function(ic) sum(coef[[ic]] * jAll), 0)
    full[abs(bareSum) <= tauFactor * jScale] <- 0
    w <- c(if (a == j) exp(gaa * remain) else 0, full)
    if (!(sum(pmax(w, 0)) > 0)) {
      # Endpoints too far apart for the remaining time: the bridge density
      # underflows and cannot be sampled
      .Infeasible()
    }
    pick <- .Sample1(w)
    if (pick == 1L) {
      break
    }
    cf <- coef[[pick - 1L]]
    target <- stats::runif(1) * w[[pick]]
    tau <- stats::uniroot(function(x) sum(cf * J(x)) - target, c(0, remain),
                          tol = 1e-12 * span)[["root"]]
    now <- now + tau
    a <- nbr[[pick - 1L]]
    times <- c(times, now)
    bins <- c(bins, a)
  }
  list(t = times, k = bins)
}


# Sample the path on branch v given the bin at its top; the bottom bin is
# drawn from the backward messages (`end = NULL`) or fixed.
.SampleBranch <- function(set, pc, beta, kTop, end = NULL) {
  if (.UseCpp()) {
    return(.CheckInfeasible(.SampleBranchCpp(set, pc, beta, kTop, end)))
  }
  if (!is.null(end)) {
    .CheckBin1(end)
  }
  .CheckBin1(kTop)
  .CheckBins(c(end, kTop), nrow(set[["Q"]]))
  slice <- pc[["slice"]]
  edges <- pc[["edges"]]
  m <- length(slice)
  if (!is.null(end)) {
    # Backward messages from a fixed end bin
    beta <- .Backward(set, pc, end = end)[["beta"]]
  }
  b <- integer(m + 1L)
  b[1] <- kTop
  for (j in seq_len(m)) {
    b[j + 1L] <- .Sample1(.SliceRow(set, slice[[j]], edges[[j]] - edges[[j + 1L]],
                                    b[j]) * beta[[j + 1L]])
  }
  jumpT <- numeric(0)
  bins <- kTop
  for (j in seq_len(m)) {
    span <- edges[[j]] - edges[[j + 1L]]
    br <- .Bridge(set, slice[[j]], span, b[j], b[j + 1L])
    jumpT <- c(jumpT, edges[[j]] - br[["t"]])
    bins <- c(bins, br[["k"]][-1])
  }
  list(t = jumpT, k = bins)
}

# Sample the path on the branch above tip v and the tip's bin, given the bin
# at its top: the branch's backward messages start from the tip's values, as
# in .Messages(), and need nothing else of the upward pass
.SampleTip <- function(tree, set, v, kTop) {
  if (.UseCpp()) {
    return(.CheckInfeasible(.SampleTipCpp(tree, set, v, kTop)))
  }
  pc <- .Pieces(tree, set, v)
  .SampleBranch(set, pc, .Backward(set, pc, .TipValues(tree, set)[v, ])[["beta"]],
                kTop)
}

# Sample bins and paths in the clade below the top of branch v
.SampleClade <- function(tree, set, msg, paths, bin, v, kTop) {
  if (.UseCpp()) {
    return(.CheckInfeasible(.SampleCladeCpp(tree, set, msg, paths, bin, v, kTop)))
  }
  nTip <- tree[["nTip"]]
  if (is.na(v) || v < 1L || v > nTip + tree[["nNode"]]) {
    stop("Node ", v, " out of range")
  }
  .CheckWhole(bin)
  path <- .SampleBranch(set, msg[["pieces"]][[v]], msg[["beta"]][[v]], kTop)
  paths[[v]] <- path
  bin[v] <- path[["k"]][[length(path[["k"]])]]
  if (v > nTip) {
    for (kid in tree[["kids"]][v - nTip, ]) {
      if (kid <= nTip && tree[["tipType"]][[kid]] == "ancestor") {
        bin[kid] <- bin[v]
      } else {
        out <- .SampleClade(tree, set, msg, paths, bin, kid, bin[v])
        paths <- out[["paths"]]
        bin <- out[["bin"]]
      }
    }
  }
  list(paths = paths, bin = bin)
}

# Draw every bin and path from the frozen tree-conditional law
.SampleTree <- function(tree, set, msg) {
  if (.UseCpp()) {
    return(.CheckInfeasible(.SampleTreeCpp(tree, set, msg)))
  }
  nAll <- tree[["nTip"]] + tree[["nNode"]]
  root <- tree[["root"]]
  origin <- .Origin(tree)
  paths <- vector("list", nAll)
  bin <- integer(nAll + origin)
  if (origin && is.null(msg[["top"]])) {
    stop("Messages of a tree with an origin need `top`, the message at the ",
         "origin")
  }
  w <- set[["prior"]] * .StartMessage(tree, msg)
  if (set[["joint"]]) {
    w <- w / set[["survive"]]
  }
  if (origin) {
    bin[nAll + 1L] <- .Sample1(w)
    return(.SampleClade(tree, set, msg, paths, bin, root, bin[[nAll + 1L]]))
  }
  bin[root] <- .Sample1(w)
  out <- list(paths = paths, bin = bin)
  for (kid in tree[["kids"]][root - tree[["nTip"]], ]) {
    out <- .SampleClade(tree, set, msg, out[["paths"]], out[["bin"]], kid,
                        out[["bin"]][root])
  }
  out
}

# Intervals of a path: bins with old (hi) and young (lo) ends
.Intervals <- function(path, top, bottom) {
  if (length(path[["k"]]) != length(path[["t"]]) + 1L) {
    stop("A path needs one more bin than jump times")
  }
  list(bin = path[["k"]], hi = c(top, path[["t"]]), lo = c(path[["t"]], bottom))
}

# log(exact / frozen) weight of one path, given the pieces of its branch
.PathWeight <- function(set, pc, path) {
  if (.UseCpp()) {
    return(.PathWeightCpp(set, pc, path))
  }
  .CheckPath(path, nrow(set[["Q"]]))
  b <- set[["bounds"]]
  edges <- pc[["edges"]]
  cuts <- sort(unique(c(edges, path[["t"]])), decreasing = TRUE)
  hi <- cuts[-length(cuts)]
  lo <- cuts[-1]
  mid <- (hi + lo) / 2
  k <- path[["k"]][findInterval(-mid, -c(edges[[1]], path[["t"]]))]
  s <- pmin(findInterval(mid, b), length(set[["slices"]]))
  eBar <- vapply(seq_along(s), function(i) set[["slices"]][[s[i]]][["eBar"]][[k[i]]], 0)
  sum(2 * set[["lambda"]][k] * (.Hermite(set[["eg"]], hi, k) -
                                  .Hermite(set[["eg"]], lo, k) - eBar * (hi - lo)))
}

# log(exact / frozen) weight of the paths on branches `nodes`.  It depends on
# the tree and the slice bounds only: `msg` is not read, and is an argument
# for the sake of earlier callers.
.LogWeight <- function(tree, set, msg = NULL, paths, nodes) {
  if (.UseCpp()) {
    return(.LogWeightCpp(tree, set, paths, nodes))
  }
  sum(vapply(nodes, function(v) .PathWeight(set, .Pieces(tree, set, v), paths[[v]]), 0))
}

# Stops unless every bin of a stored state is one of the nBin bins of the
# model: a state from a finer grid would index past the model's arrays.  The
# messages, and the order of the checks, are those of the C++ engine.
.CheckBins <- function(bins, nBin) {
  .CheckWhole(bins)
  bad <- bins[is.na(bins) | bins < 1L | bins > nBin]
  if (length(bad)) {
    stop("Bin ", bad[[1]], " out of range for a model with K = ", nBin, " bins")
  }
}

# R indexing would truncate a fractional bin silently.  Messages and their
# order are those of WholeBin() and BinsFromR() in src/paths.cpp.
.CheckWhole <- function(bins) {
  if (is.null(bins)) {
    return(invisible())
  }
  if (!is.numeric(bins)) {
    stop("Bins must be numbers")
  }
  if (is.double(bins)) {
    bad <- which(!is.na(bins) &
                   (bins != trunc(bins) | abs(bins) > .Machine$integer.max))
    if (length(bad)) {
      b <- bins[[bad[[1]]]]
      what <- if (is.finite(b) && b != trunc(b)) " is not a whole number" else
        " out of range"
      stop("Bin ", sprintf("%.15g", b), what)
    }
  }
}

# Bin arguments: one number each, read in turn as the C++ engine reads them
.CheckBin1 <- function(...) {
  for (k in list(...)) {
    if (length(k) != 1L) {
      stop("A bin must be a single value")
    }
    .CheckWhole(k)
  }
}

# A stored path: whole bins, one more than jump times, each in the model
.CheckPath <- function(path, nBin) {
  .CheckWhole(path[["k"]])
  if (length(path[["k"]]) != length(path[["t"]]) + 1L) {
    stop("A path needs one more bin than jump times")
  }
  .CheckBins(path[["k"]], nBin)
}

# Exact log augmented density (spec equation 3.4), start at the root or, with
# an origin, at the top of the stem
.LogAugmented <- function(tree, set, paths, bin) {
  if (.UseCpp()) {
    return(.LogAugmentedCpp(tree, set, paths, bin))
  }
  origin <- .Origin(tree)
  if (!.Compatible(tree, set[["condition"]], origin)) {
    return(-Inf)
  }
  nTip <- tree[["nTip"]]
  .CheckWhole(bin)
  if (length(bin) < nTip + tree[["nNode"]] + origin) {
    stop("Need one bin per node")
  }
  age <- tree[["age"]]
  nodes <- .PathNodes(tree)
  top <- .TopAge(tree, nodes)
  ints <- lapply(seq_along(nodes), function(i) {
    .Intervals(paths[[nodes[[i]]]], top[[i]], age[[nodes[[i]]]])
  })
  k <- unlist(lapply(ints, `[[`, "bin"))
  hi <- unlist(lapply(ints, `[[`, "hi"))
  lo <- unlist(lapply(ints, `[[`, "lo"))
  Q <- set[["Q"]]
  internal <- tree[["postorder"]]
  tips <- seq_len(nTip)
  start <- bin[if (origin) nTip + tree[["nNode"]] + 1L else tree[["root"]]]
  scored <- c(internal, tips[tree[["tipType"]] != "ancestor"])
  .CheckBins(c(k, bin[scored], start), nrow(Q))
  jumps <- do.call(rbind, lapply(nodes, function(v) {
    kk <- paths[[v]][["k"]]
    if (length(kk) > 1L) cbind(kk[-length(kk)], kk[-1]) else NULL
  }))
  lambda <- set[["lambda"]]
  pathPart <- sum((diag(Q)[k] - set[["sigma"]][k]) * (hi - lo) +
                    2 * lambda[k] * (.Hermite(set[["eg"]], hi, k) -
                                       .Hermite(set[["eg"]], lo, k))) +
    (if (is.null(jumps)) 0 else sum(log(Q[jumps])))
  bif <- internal[!tree[["sampled"]][internal - nTip] &
                    (internal != tree[["root"]] | origin)]
  sa <- internal[tree[["sampled"]][internal - nTip]]
  scoredTips <- tips[tree[["tipType"]] != "ancestor"]
  tipPart <- sum(log(.TipValues(tree, set)[cbind(scoredTips, bin[scoredTips])]))
  survive <- set[["survive"]]
  prior <- set[["prior"]]
  condition <- if (set[["joint"]]) {
    sv <- survive[[start]]
    if (!isTRUE(sv > 0)) return(-Inf)
    log(sv)
  } else {
    ps <- sum(prior * survive)
    if (!isTRUE(ps > 0)) return(-Inf)
    log(ps)
  }
  log(prior[[start]]) + pathPart + sum(log(lambda[bin[bif]])) +
    sum(log(set[["psi"]][bin[sa]] * (1 - set[["removal"]]))) + tipPart - condition
}
