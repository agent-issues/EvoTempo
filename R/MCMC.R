#' Default parameter priors
#'
#' Log-normal priors on the positive dCET parameters, as a named list of
#' functions returning log densities.  Under the default tempo location
#' (`location = "mean"`, see [TempoGrid()]) the rate parameters are
#' lineage-mean rates, so their priors are priors on lineage-mean rates.
#'
#' @param meanlog,sdlog Named numeric vectors giving the parameters of each
#' log-normal prior; names select the parameters.
#' @returns `TempoPriors()` returns a named list of functions, each giving the
#' log prior density of one parameter.
#' @examples
#' priors <- TempoPriors()
#' priors$theta(0.1)
#' @family dCET inference
#' @export
TempoPriors <- function(meanlog = c(lambda = log(0.5), mu = log(0.2),
                                    psi = log(0.1), theta = log(0.1),
                                    s = log(0.8)),
                        sdlog = c(lambda = 0.5, mu = 0.5, psi = 0.5,
                                  theta = 0.75, s = 0.3)) {
  if (!setequal(names(meanlog), names(sdlog))) {
    stop("`meanlog` and `sdlog` must name the same parameters")
  }
  sdlog <- sdlog[names(meanlog)]
  out <- lapply(names(meanlog), function(p) {
    m <- meanlog[[p]]
    s <- sdlog[[p]]
    force(m)
    force(s)
    function(x) stats::dlnorm(x, m, s, log = TRUE)
  })
  names(out) <- names(meanlog)
  out
}

.LogPrior <- function(par, priors) {
  joint <- attr(priors, "joint")
  if (is.null(joint)) {
    sum(vapply(names(priors), function(p) priors[[p]](par[[p]]), 0))
  } else {
    joint(par)
  }
}

# The priors of a chain: `priors` itself or, with a joint density `logPrior`,
# a list named by the free parameters that carries it as attribute "joint"
.JointPriors <- function(priors, logPrior, start) {
  if (is.null(logPrior)) {
    if (is.character(priors)) {
      stop("`priors` must be a list of functions unless `logPrior` is given")
    }
    return(priors)
  }
  if (!is.function(logPrior)) {
    stop("`logPrior` must be a function of a list of parameters")
  }
  if (!is.character(priors)) {
    stop("With `logPrior`, `priors` must be a character vector naming the ",
         "free parameters")
  }
  if (anyDuplicated(priors) || !all(priors %in% names(start))) {
    stop("`priors` must name elements of `start`, each once")
  }
  # The Gamma shape `alpha` has its own move, which does not evaluate this
  Joint <- function(par) logPrior(par[setdiff(names(par), "alpha")])
  atStart <- Joint(as.list(start))
  if (!is.numeric(atStart) || length(atStart) != 1L || !is.finite(atStart)) {
    stop("`logPrior` must give a single finite number at `start`")
  }
  structure(setNames(vector("list", length(priors)), priors), joint = Joint)
}

# Shared random-walk parameter update: multiplicative proposals.  Target is
# called with the name of the proposed parameter as a third argument so it
# can skip recomputing terms that do not depend on it (Round-2 perf).
.ParameterSweep <- function(par, priors, step, current, Target) {
  joint <- attr(priors, "joint")
  accepted <- setNames(logical(length(priors)), names(priors))
  for (p in names(priors)) {
    proposal <- par
    factor <- exp(step[[p]] * (stats::runif(1) - 0.5))
    proposal[[p]] <- par[[p]] * factor
    lp <- if (is.null(joint)) priors[[p]](proposal[[p]]) else joint(proposal)
    if (!is.finite(lp)) {
      next
    }
    candidate <- tryCatch(
      Target(proposal, current, p),
      infeasibleProposal = function(e) list(value = -Inf)
    )
    oldLp <- if (is.null(joint)) priors[[p]](par[[p]]) else joint(par)
    logRatio <- candidate[["value"]] + lp - current[["value"]] - oldLp + log(factor)
    if (is.finite(logRatio) && log(stats::runif(1)) < logRatio) {
      par <- proposal
      current <- candidate
      accepted[[p]] <- TRUE
    }
  }
  list(par = par, current = current, accepted = accepted)
}

# Longest step of a multiplicative move: one proposal changes a value at most
# tenfold, up or down
.kMaxStep <- log(100)

.Adapt <- function(step, rate, target = 0.3) {
  pmin(step * exp(rate - target), .kMaxStep)
}

# Cache pinning. When EVOTEMPO_CACHE_CHECK=1, assert before every move and at
# the end of every iteration that st$augLL and st$charLL agree with a fresh
# recomputation to machine precision, that the upward pass kept in st$msg, if
# any, is that of the current tree and frozen model, and that the frozen model
# has all its slices.  After an accepted tree move st$set is that of the old
# node ages (see .TreeMove()), so st$augLL is also compared with its value on a
# set rebuilt for the current tree, to .kStaleSetTolerance.  Fast no-op when
# disabled.
.CacheCheckOn <- function() identical(Sys.getenv("EVOTEMPO_CACHE_CHECK"), "1")
# Largest |st$augLL - augLL on a rebuilt set| that .CacheCheck() accepts:
# absolute (nats) plus relative to |augLL|.  The stale-set error is the
# interpolation error of E and G at ages off the set's grid: at most 1.5e-5
# over 32538 accepted tree moves of K = 51 production chains, and about 1e-10
# of |augLL| on large trees with paths in the fastest bins.  An error that
# could change acceptance decisions is far larger.
.kStaleSetTolerance <- c(absolute = 1e-3, relative = 1e-8)
# The part of .CacheCheck() for st$augLL, which is NULL between path moves
.CheckAugmented <- function(st, model) {
  if (is.null(st[["augLL"]])) return(invisible(NULL))
  freshAug <- .LogAugmented(st[["tree"]], st[["set"]], st[["paths"]], st[["bin"]])
  if (!isTRUE(all.equal(freshAug, st[["augLL"]], tolerance = 1e-12))) {
    stop(sprintf(".CacheCheck: st$augLL=%.17g fresh=%.17g (diff=%.3g)",
                 st[["augLL"]], freshAug, freshAug - st[["augLL"]]))
  }
  if (!.SameSet(st[["set"]], st[["tree"]], st[["par"]])) {
    rebuilt <- .Precompute(st[["tree"]], st[["par"]], model)
    rebuiltAug <- .LogAugmented(st[["tree"]], rebuilt, st[["paths"]],
                                st[["bin"]])
    tol <- sum(.kStaleSetTolerance * c(1, abs(st[["augLL"]])))
    if (!isTRUE(abs(rebuiltAug - st[["augLL"]]) <= tol)) {
      stop(sprintf(
        ".CacheCheck: st$augLL=%.17g, rebuilt set=%.17g (diff=%.3g)",
        st[["augLL"]], rebuiltAug, rebuiltAug - st[["augLL"]]
      ))
    }
  }
}

# `heat`: the power on the character likelihood of the level that `st` is
# at (MC3 heat times `charPower`); st$charLL holds the powered value
.CacheCheck <- function(st, model, characters, nState, gammaRates, heat = 1) {
  if (!.CacheCheckOn()) return(invisible(NULL))
  .CheckAugmented(st, model)
  if (!is.null(characters)) {
    lengths <- .CharacterLengths(st[["tree"]], st[["set"]][["grid"]][["x"]],
                                 st[["paths"]], st[["par"]][["rate"]],
                                 model[["gamma"]])
    .gammaRates[["last"]] <- NULL
    freshChar <- if (gammaRates) {
      MkLikelihood(st[["tree"]], characters, lengths, alpha = st[["par"]][["alpha"]])
    } else {
      MkLikelihood(st[["tree"]], characters, lengths, nState)
    }
    freshChar <- if (heat == 0) 0 else heat * freshChar
    if (!isTRUE(all.equal(freshChar, st[["charLL"]], tolerance = 1e-12))) {
      stop(sprintf(".CacheCheck: st$charLL=%.17g fresh=%.17g (diff=%.3g)",
                   st[["charLL"]], freshChar, freshChar - st[["charLL"]]))
    }
  }
  if (length(.MissingSlices(st[["set"]]))) {
    stop(".CacheCheck: st$set lacks slices ",
         paste(.MissingSlices(st[["set"]]), collapse = ", "))
  }
  if (!is.null(st[["msg"]])) {
    # The messages are a deterministic function of the tree and the set
    fresh <- .Messages(st[["tree"]], st[["set"]])
    if (!identical(st[["msg"]], fresh)) {
      stop(".CacheCheck: st$msg is not .Messages() of the current tree and set (",
           paste(all.equal(st[["msg"]], fresh, tolerance = 0), collapse = "; "), ")")
    }
  }
  invisible(NULL)
}


#' MCMC on the marginal dCET tree likelihood
#'
#' Random-walk Metropolis on the parameters of a fixed time tree, using the
#' exact tempo-marginal likelihood of [TreeLikelihood()].
#' The reference against which [TempoMCMC()] is validated (rung 4).
#'
#' @inheritParams TreeLikelihood
#' @param start Named list giving starting values of all parameters; those
#' without a prior are held fixed.
#' @param priors Named list of functions giving log prior densities, as from
#' [TempoPriors()], whose names select the free parameters; with `logPrior`,
#' character vector naming the free parameters.
#' @param nIter Integer giving the number of iterations after burn-in.
#' @param burnin Integer giving the number of burn-in iterations, during which
#' step sizes adapt.
#' @param thin Integer giving the interval between stored samples.
#' @param logPrior Optional function giving the joint log prior density of the
#' free parameters, on their natural scale, from a named list of all
#' parameters (without the Gamma shape `alpha`).
#' @inheritParams TreeLikelihood
#' @inheritParams TempoEngine
#' @returns `MarginalMCMC()` returns a data frame of samples: one column per
#' free parameter, and `logLik`.
#' @examples
#' tree <- structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
#'                        edge.length = c(1, 2, 2, 3), tip.label = c("a", "b", "c"),
#'                        Nnode = 2), class = "phylo")
#' set.seed(1)
#' MarginalMCMC(tree, DCETModel(nBin = 11, zRange = c(-2, 2)),
#'              list(lambda = 0.5, mu = 0.2, theta = 0.1, s = 1),
#'              TempoPriors()[c("lambda", "mu")], nIter = 20, burnin = 10)
#' @family dCET inference
#' @export
MarginalMCMC <- function(tree, model, start, priors, nIter, burnin = 0,
                         thin = 1, character = NULL, nState = 2L,
                         engine = getOption("EvoTempo.engine", "cpp"),
                         logPrior = NULL) {
  old <- options(EvoTempo.engine = TempoEngine(engine))
  on.exit(options(old))
  priors <- .JointPriors(priors, logPrior, start)
  tree <- TempoTree(tree)
  # MarginalMCMC() has no CharLL to cache; accept the extra arg and ignore it
  Target <- function(par, current, propParam = NULL) {
    list(value = .SolverInfeasible(
      TreeLikelihood(tree, par, model, character, nState)
    ))
  }
  .RunParameterChain(start, priors, nIter, burnin, thin, Target)
}

.RunParameterChain <- function(par, priors, nIter, burnin, thin, Target) {
  par <- as.list(par)
  current <- Target(par)
  step <- setNames(rep(1, length(priors)), names(priors))
  nKeep <- nIter %/% thin
  out <- matrix(NA_real_, nKeep, length(priors) + 1L,
                dimnames = list(NULL, c(names(priors), "logLik")))
  hits <- numeric(length(priors))
  for (i in seq_len(burnin + nIter)) {
    sweep <- .ParameterSweep(par, priors, step, current, Target)
    par <- sweep[["par"]]
    current <- sweep[["current"]]
    hits <- hits + sweep[["accepted"]]
    if (i <= burnin && i %% 20 == 0) {
      step <- .Adapt(step, hits / 20)
      hits <- 0 * hits
    }
    j <- i - burnin
    if (j > 0 && j %% thin == 0) {
      out[j / thin, ] <- c(unlist(par[names(priors)]), current[["value"]])
    }
  }
  as.data.frame(out)
}

#' Data-augmented dCET MCMC
#'
#' Samples parameters jointly with the tempo path on every branch of a time
#' tree, under the exact augmented density (spec section 3.4), optionally with
#' discrete characters scored on tempo-weighted branch lengths and with moves
#' on node ages, fossil ages and topology.
#'
#' Path moves propose from a frozen-extinction model, in which
#' \eqn{E(\tau)} is held at its value at the midpoint of each of `nSlice`
#' time slices: whole-tree forward-filtering backward-sampling (`tree`);
#' `node`, which redraws a node's bin and its incident paths from their frozen
#' conditional law; `tip`, which redraws a terminal branch and its tip bin;
#' and `branch`, which redraws one path between fixed end bins.
#' Within each slice, paths are drawn exactly from the endpoint-conditioned
#' frozen law (Hobolth & Stone 2009, direct sampling).
#' Every path move is accepted by Metropolis-Hastings on the ratio of exact to
#' frozen densities, times the character likelihood ratio, so the chain
#' targets the exact model.
#'
#' `joint` proposes each free parameter in turn together with a fresh FFBS
#' draw of every path under the proposed value; its acceptance ratio uses the
#' frozen likelihood and the exact-to-frozen weight, so it mixes like MCMC on
#' the marginal likelihood (at the cost of one FFBS draw per parameter).
#' Without it, parameters such as `theta` that the paths determine closely
#' mix slowly, at least without characters.
#'
#' `shift` moves every bin (nodes, tips and every piece of every path) by
#' \eqn{m = \pm 1} with probability 1/2 each, keeping the jump times, so
#' that log-tempo moves by \eqn{d = m h s} everywhere (\eqn{h} the bin
#' spacing in units of `s`).
#' Each free parameter that tempo scales is multiplied by
#' \eqn{e^{-e_p d}}, \eqn{e_p} its exponent: `rate` by \eqn{e^{-\gamma d}},
#' `lambda` and `mu` by \eqn{e^{-\beta d}}, `psi` by \eqn{e^{-\delta d}}
#' and `theta` by \eqn{e^{-\alpha d}}.
#' The map is a bijection whose inverse is the shift by \eqn{-m}; the
#' Hastings ratio is its Jacobian, \eqn{\prod_p p'/p}, and a shift that
#' would leave the grid is rejected.
#' With `rate` free, the tempo-weighted lengths, and so the character
#' likelihood, are unchanged exactly, so the move travels along the ridge
#' between `rate` and the overall tempo level that the characters leave
#' (spec section 9.1; issue #19).
#'
#' With characters, the whole-tree draws of `tree` and `joint` ignore the
#' characters and are almost never accepted, so the default schedule
#' ([TempoMoves()]) omits them and instead runs local path moves in
#' proportion to the size of the tree.
#' A fractional count \eqn{n + f} runs \eqn{n} moves and, with probability
#' \eqn{f}, one more.
#' At the end of burn-in, `tree` and `joint` are dropped, with a warning, if
#' their acceptance over at least 100 burn-in proposals was below
#' `minAcceptance` and another whole-tree draw, or both `node` and `tip`,
#' remain; set `minAcceptance = 0` to keep a fixed schedule such as
#' `moves = c(tree = 1)`.
#' Move frequencies change only during burn-in, so the sampling phase is a
#' fixed mixture of kernels.
#'
#' Tree moves: `nodeAge` redraws the age of a bifurcation
#' uniformly between its children and parent (with `start = "origin"`, the
#' root's too, between its children and the origin); `fossilAge` redraws a fossil's
#' age within its stratigraphic range (see [TempoTree()]); `slide` prunes a
#' subtree and regrafts it at a uniform height onto a uniformly chosen branch
#' crossing that height; `fnpr` prunes a subtree and regrafts its parent, at
#' its unchanged age, onto a nearby branch crossing that age: one chosen
#' uniformly among those whose most recent common ancestor with the old
#' attachment point, in the tree without the subtree, is no older than a
#' threshold \eqn{H}.  With probability 1/2, \eqn{H} admits every branch
#' (as RevBayes's `mvFNPR`); otherwise \eqn{H - t_p} is log-uniform on
#' \eqn{[(R - t_p) / 100, R - t_p]}, with \eqn{t_p} the parent's age and
#' \eqn{R} the root age, which gives local rearrangements (as `mvNarrow`);
#' `saJump` converts a fossil tip to a sampled ancestor
#' or back (Gavryushkina et al. 2014).
#' Each redraws affected node bins and paths from the frozen model, with
#' proposal densities in the Hastings ratio.
#' The target is the density of the unoriented labelled tree, i.e. the
#' oriented density of [TreeLikelihood()] times \eqn{2^{|V|}}, \eqn{|V|} the
#' number of bifurcations.
#'
#' The start age is fixed unless it has a prior in `agePriors`, and must then
#' have a finite log prior density at the start.
#' With `start = "origin"` the root may be a sampled ancestor, as in the
#' fossilized birth-death model, and `saJump` moves a fossil child of the root
#' to and from it; with `start = "root"` it may not.
#' With `start = "root"`, `rootAge` scales the distance between the root and
#' its older child by \eqn{e^{u}}, \eqn{u \sim U(-\epsilon/2, \epsilon/2)},
#' rebuilds the frozen model at the new root age (its E grid and slices end
#' there) and redraws the paths on the two root branches between their
#' fixed end bins.
#' The survival conditioning is evaluated at the current root age, so the
#' target is the root-age prior times the likelihood conditioned on survival
#' from that age (spec section 6).
#' With `start = "origin"`, the stem carries a path from the origin bin
#' (drawn from the start-bin prior) to the root, the root carries a
#' \eqn{\lambda} factor, survival is that of the single stem lineage, and
#' `originAge` scales the stem length in the same way, redrawing the stem's
#' path.
#' Step sizes \eqn{\epsilon} adapt during burn-in, to at most \eqn{\log 100}:
#' no scale move changes a value more than tenfold.
#'
#' Characters follow the Mk model on branch lengths
#' \eqn{\ell_e = c \int_e e^{\gamma x} dt}, with \eqn{c} the parameter `rate`
#' and \eqn{\gamma} from `model`; see [MkLikelihood()].
#' Characters from [MkCharacters()] may have their own numbers of states, be
#' ordered, hold sets of states, be conditioned on variability, and have
#' rates that vary among characters: with `nRateCat > 1`, each character's
#' lengths are scaled by discrete Gamma rates with shape \eqn{\alpha}
#' (`start$alpha`; not the tempo exponent `model$alpha` of `theta`), which
#' multiply the tempo-dependent rate.
#' \eqn{\alpha} is fixed unless `charPriors$alpha` gives its log prior
#' density; it then has its own move, once per iteration after the parameter
#' sweep, which scales it by \eqn{e^{u}}, \eqn{u \sim U(-\epsilon/2,
#' \epsilon/2)}, with the characters' likelihood at the current paths, and
#' whose step \eqn{\epsilon} adapts during burn-in.
#' Matrices of characters (not from [MkCharacters()]) are scored as before,
#' with one number of states, `nState`.
#'
#' Independent priors go in `priors`; `logPrior` gives a joint one, which
#' should return `-Inf` outside its support.
#' It is a density of the parameters themselves: a prior on functions of them
#' must be multiplied by the Jacobian of those functions with respect to the
#' parameters.
#' For net diversification \eqn{d = \lambda - \mu}, turnover
#' \eqn{r = \mu / \lambda} and sampling proportion
#' \eqn{q = \psi / (\mu + \psi)}, that is
#' \eqn{|\partial(d, r, q) / \partial(\lambda, \mu, \psi)| =
#' (\lambda - \mu) \mu / (\lambda^2 (\mu + \psi)^2)} (see Examples).
#'
#' `record` keeps what `samples` does not, such as the sampled trees, or writes
#' it to a file as the chain runs.
#' Its argument `state` is a list with elements `tree`, a
#' [`TempoTree`][TempoTree()]; `par`, the parameters; `bin`, the tempo bin of
#' each node (at a sampled-ancestor tip, that of its parent), then, with
#' `start = "origin"`, that of the origin; and `paths`, the tempo path on the
#' branch above each node,
#' with its bins `k` from top to bottom and the ages `t` of the jumps between
#' them (`NULL` at a sampled-ancestor tip and, with
#' `start = "root"`, at the root).
#' Nodes are numbered as in `tree`; [TempoPhylo()] converts it to class `phylo`,
#' renumbering them.
#' The log-tempo of bin `k` is element `k` of
#' `TempoGrid(nBin, zRange, par$s, location)$x`, with the settings of `model`.
#' Drawing random numbers or scoring characters in `record` does not affect the
#' chain.
#' An error in it stops the run, which then returns nothing: write the records
#' of a long run to a file.
#'
#' `resume` continues a chain from the `checkpoint` that every run returns,
#' exactly as if it had not stopped, so that a long run can be made, and saved
#' with [saveRDS()], in parts.
#' The chain keeps the settings of the first call; only `nIter`, `thin` and
#' `record` may be given.
#' `thin` stays as it was unless given; `record` must be given again, and the
#' `i` that it receives counts on from the earlier calls.
#' Burn-in belongs to the first call, which may have `nIter = 0`.
#' The session's random number generator is set to where the chain left it,
#' whatever [set.seed()] said before.
#' Priors are saved with the environment in which they were made, so make them
#' where there are no large objects; but objects in the global environment are
#' not saved, and must have the same values when the chain is resumed.
#'
#' With `nChain > 1` the chains are Metropolis-coupled (Geyer 1991).
#' Level \eqn{r} of a ladder of `nChain` levels raises the character
#' likelihood (after `charPower`) to the heat
#' \eqn{h_r = 1 / (1 + \Delta (r - 1))}, \eqn{\Delta}
#' being `deltaHeat`; the priors and the augmented density of the tree and
#' its paths are not heated, so every move proposes as it does in the cold
#' chain.
#' In each iteration every level runs the move schedule in turn, coldest
#' first; then, every `swapInterval` iterations, the states at one pair of
#' adjacent levels \eqn{a, b}, chosen uniformly, exchange levels with
#' probability \eqn{\min(1, (L_b / L_a)^{h_a - h_b})}, \eqn{L} being their
#' character likelihoods.
#' Step sizes, and the moves dropped after burn-in, belong to a level, not to
#' a state.
#' Only the cold level (\eqn{h = 1}) is sampled, so the cost per iteration
#' is `nChain` times that of a single chain.
#' All levels draw from one stream of random numbers, and `nChain = 1` draws
#' exactly the numbers of an uncoupled chain.
#'
#' @inheritParams MarginalMCMC
#' @inheritParams MkLikelihood
#' @param nSlice Integer giving the number of time slices of the proposal.
#' @param moves Named numeric vector giving the number of each move per
#' iteration (see Details); unnamed moves are not used.  Defaults to
#' [TempoMoves()] for `tree` and, unless `charPower` is 0, `characters`.
#' @param characters Optional matrix of character states, as for
#' [MkLikelihood()], or characters prepared by [MkCharacters()].
#' @param updateParameters Logical; if `FALSE`, hold parameters fixed (`shift`
#' then moves the bins only), including a free `alpha`, whose acceptance is
#' then 0.
#' @param minAcceptance Numeric giving the burn-in acceptance below which
#' `tree` and `joint` moves are dropped after burn-in (see Details).
#' @param agePriors Named list of functions giving log prior densities of
#' the root age (`root`; with `start = "root"`) and of the origin age
#' (`origin`; with `start = "origin"`), needed by the `rootAge` and
#' `originAge` moves.
#' @param charPriors Named list of functions giving log prior densities of
#' parameters of the character model: `alpha`, the shape of the Gamma rates
#' among characters (for [MkCharacters()] with `nRateCat > 1`), which is
#' then free; without it (or with `charPriors = NULL`), `alpha` stays at
#' `start$alpha`.
#' @param nChain Integer specifying the number of Metropolis-coupled chains,
#' of which one is cold.
#' @param deltaHeat Numeric specifying the increment \eqn{\Delta} of the
#' heat ladder (see Details).
#' @param swapInterval Integer specifying the number of iterations between
#' attempts to swap two adjacent levels.
#' @param charPower Numeric specifying the power to which the character
#' likelihood is raised, as for stepping-stone sampling; 0 ignores the
#' characters.
#' @param record Optional function called as `record(state, i)` at sample `i`
#' after burn-in, whose values are returned in `records` (see Details).
#' @param resume Optional `checkpoint` of an earlier run to continue for `nIter`
#' iterations (see Details).
#' @returns `TempoMCMC()` returns a list with elements
#' - `samples`: data frame with one column per free parameter, then, with
#'   Gamma rates among characters, `alpha` (so the later columns move by
#'   one; index them by name), then `logPost`
#'   (log augmented density, plus `charPower` times the character
#'   log-likelihood, log prior of the
#'   parameters, of a free `alpha`, and, when `rootAge` or `originAge` moves
#'   it, log prior of the start age), `rootBin` (the bin at the root), `meanX`
#'   (lineage-time-averaged log-tempo over the tree) and
#'   tree statistics: `nAncestor`, `treeLength`, `meanNodeAge` (of non-root
#'   bifurcations), `cherries`, `oldestFossil`, `youngestFossil`, `clock`
#'   (\eqn{\sum_e \int_e e^x dt}) and `inverseClock`
#'   (\eqn{\sum_e \int_e e^{-x} dt}), over the branches below the root,
#'   `rootAge`, and with `start = "origin"`, `originAge` and `originBin`
#'   (the bin at the origin, whose prior is the start-bin prior; `rootBin`
#'   is then the bin at the end of the stem).  With `characters`, the last
#'   column is `charLL`, their log-likelihood (with `nChain > 1`, the cold
#'   chain's), not raised to `charPower` or a heat.
#'   With an origin, `meanX` (like `occupancy` and `branchX`) includes the
#'   stem, while `treeLength`, `clock` and `inverseClock` do not;
#' - `occupancy`: matrix of time spent in each bin (columns), per sample,
#'   over every branch with a path (with an origin, including the stem);
#' - `branchX`: matrix of the time-averaged log-tempo on each branch with a
#'   path (with an origin, including the stem; for chains without tree
#'   moves);
#' - `acceptance`: acceptance rate of each move after burn-in (zero for
#'   moves not run), including the `alpha` move when `alpha` is free;
#' - `burninAcceptance`: acceptance rate of each move during burn-in, or
#'   `NULL` without burn-in;
#' - `moves`: the move counts used after burn-in;
#' - `state`: the final state, whose `charLL` is multiplied by `charPower`;
#' - with `nChain > 1`, `heats`, the heat of each level, and `swaps`, a data
#'   frame with one row per pair of adjacent levels giving their heats
#'   (`hotter`, `colder`) and the swaps attempted (`tries`) and `accepted`
#'   after burn-in, with their `rate`;
#' - with `record`, `records`, a list of its value at each sample;
#' - `checkpoint`: what `resume` needs to continue the chain.
#'
#' Samples, acceptance rates and swaps are those of one call, not of the calls
#' that it resumes.
#'
#' Acceptance rates, move counts and the state are those of the cold level.
#'
#' `logPost` includes the density of the sampled tempo paths, which changes with
#' their number of jumps, so it can rise by thousands without a better fit. Use
#' it to check mixing, not to compare samples or models. The fit to the
#' characters is their log-likelihood alone, `charLL`.
#' @references
#' Geyer CJ (1991). Markov chain Monte Carlo maximum likelihood. In Keramidas
#' EM (ed.), Computing Science and Statistics: Proceedings of the 23rd
#' Symposium on the Interface, pp. 156--163. Interface Foundation, Fairfax
#' Station.
#'
#' Gavryushkina A, Welch D, Stadler T, Drummond AJ (2014). Bayesian inference
#' of sampled ancestor trees for epidemiology and fossil calibration. PLoS
#' Computational Biology 10:e1003919. \doi{10.1371/journal.pcbi.1003919}
#'
#' Hobolth A, Stone EA (2009). Simulation from endpoint-conditioned,
#' continuous-time Markov chains on a finite state space, with applications to
#' molecular evolution. Annals of Applied Statistics 3:1204--1231.
#' \doi{10.1214/09-AOAS247}
#' @examples
#' tree <- structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
#'                        edge.length = c(1, 2, 2, 3), tip.label = c("a", "b", "c"),
#'                        Nnode = 2), class = "phylo")
#' set.seed(1)
#' run <- TempoMCMC(tree, DCETModel(nBin = 11, zRange = c(-2, 2)),
#'                  list(lambda = 0.5, mu = 0.2, theta = 0.1, s = 1),
#'                  TempoPriors()[c("lambda", "theta")], nIter = 5, nSlice = 4)
#' run$samples
#'
#' # Net diversification ~ Exp(1); turnover, sampling proportion ~ U(0, 1)
#' LogPrior <- function(par) {
#'   with(par, if (lambda <= mu) -Inf else {
#'     dexp(lambda - mu, 1, log = TRUE) +
#'       log((lambda - mu) * mu / (lambda * (mu + psi))^2)
#'   })
#' }
#' run <- TempoMCMC(tree, DCETModel(nBin = 11, zRange = c(-2, 2)),
#'                  list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.1, s = 1),
#'                  c("lambda", "mu", "psi"), nIter = 5, nSlice = 4,
#'                  logPrior = LogPrior)
#'
#' # Record the sampled trees
#' run <- TempoMCMC(tree, DCETModel(nBin = 11, zRange = c(-2, 2)),
#'                  list(lambda = 0.5, mu = 0.2, theta = 0.1, s = 1),
#'                  TempoPriors()["lambda"], nIter = 5, nSlice = 4,
#'                  moves = c(TempoMoves(tree), nodeAge = 2, slide = 2),
#'                  record = function(state, i) TempoPhylo(state$tree))
#' run$records[[5]]$edge.length
#'
#' # Continue the chain
#' more <- TempoMCMC(resume = run$checkpoint, nIter = 5)
#' rbind(run$samples, more$samples)
#' @family dCET inference
#' @importFrom stats setNames
#' @export
TempoMCMC <- function(tree, model, start, priors, nIter, burnin = 0, thin = 1,
                      nSlice = 20, moves = NULL, characters = NULL,
                      nState = 2L, updateParameters = TRUE, minAcceptance = 0.01,
                      agePriors = list(), charPriors = list(), nChain = 1L,
                      deltaHeat = 0.1, swapInterval = 1L,
                      engine = getOption("EvoTempo.engine", "cpp"),
                      charPower = 1, logPrior = NULL, record = NULL,
                      resume = NULL) {
  perCall <- c("nIter", "thin", "record", "resume")
  if (is.null(resume)) {
    args <- mget(setdiff(names(formals()), perCall))
  } else {
    if (!inherits(resume, "TempoCheckpoint")) {
      stop("`resume` must be the `checkpoint` of an earlier run")
    }
    extra <- setdiff(names(match.call())[-1], perCall)
    if (length(extra)) {
      stop("A resumed chain keeps its settings: remove ",
           paste0("`", extra, "`", collapse = ", "))
    }
    if (!identical(resume[["version"]], getNamespaceVersion("EvoTempo"))) {
      warning("`resume` was made by another version of EvoTempo, so the chain ",
              "may not continue exactly", call. = FALSE)
    }
    args <- resume[["args"]]
    list2env(args, environment())
    if (missing(thin)) thin <- resume[["thin"]]
  }
  old <- options(EvoTempo.engine = TempoEngine(engine))
  on.exit(options(old))
  priors <- .JointPriors(priors, logPrior, start)
  if (!is.numeric(charPower) || !isTRUE(is.finite(charPower) & charPower >= 0)) {
    stop("`charPower` must be a single non-negative number")
  }
  .CheckRecord(record)
  tree <- .NoRootAncestor(.ForModel(TempoTree(tree), model))
  Count <- function(n) {
    is.numeric(n) && length(n) == 1L && isTRUE(is.finite(n) & n >= 1 & n == floor(n))
  }
  # A product such as 0.14 * 100 is a whole number but for rounding error
  Whole <- function(n) {
    if (is.numeric(n) && isTRUE(abs(n - round(n)) < 1e-8)) round(n) else n
  }
  nIter <- Whole(nIter)
  burnin <- Whole(burnin)
  thin <- Whole(thin)
  if (!Count(nChain) || !Count(swapInterval) || !Count(thin)) {
    stop("`nChain`, `swapInterval` and `thin` must be positive whole numbers")
  }
  if (!Count(nIter + 1) || !Count(burnin + 1)) {
    stop("`nIter` and `burnin` must be non-negative whole numbers")
  }
  if (nChain > 1 && (is.null(characters) || .NCharacters(characters) == 0)) {
    stop("`nChain > 1` needs `characters`: heat applies to their likelihood")
  }
  if (!is.numeric(deltaHeat) || !isTRUE(is.finite(deltaHeat) & deltaHeat > 0)) {
    stop("`deltaHeat` must be a single positive number")
  }
  origin <- .Origin(tree)
  moveNames <- c("tree", "node", "tip", "branch", "joint", "shift", "nodeAge",
                 "fossilAge", "slide", "fnpr", "saJump", "rootAge", "originAge")
  if (is.null(moves)) {
    moves <- TempoMoves(tree, if (charPower > 0) characters, model)
  }
  if (!all(names(moves) %in% moveNames)) {
    stop("Unknown move: ", paste(setdiff(names(moves), moveNames), collapse = ", "))
  }
  if (!is.numeric(moves) || !all(is.finite(moves) & moves >= 0)) {
    stop("`moves` must be numeric, finite and non-negative")
  }
  if (!is.numeric(minAcceptance) || !isTRUE(is.finite(minAcceptance))) {
    stop("`minAcceptance` must be a single number")
  }
  moves <- replace(setNames(numeric(length(moveNames)), moveNames), names(moves),
                   moves)
  ageMoves <- c(rootAge = "root", originAge = "origin")
  for (move in names(ageMoves)[moves[names(ageMoves)] > 0]) {
    if ((move == "originAge") != origin) {
      stop("`", move, "` needs `start = \"", if (origin) "root" else "origin", "\"`",
           if (origin) "; with an origin, `nodeAge` moves the root" else "")
    }
    if (!is.function(agePriors[[ageMoves[[move]]]])) {
      stop("`", move, "` needs a prior `agePriors$", ageMoves[[move]], "`")
    }
    # Outside the prior's support the move could never leave the start age
    if (!is.finite(agePriors[[ageMoves[[move]]]](.StartAge(tree)))) {
      stop("The start age (", signif(.StartAge(tree), 6), ") is outside the ",
           "support of `agePriors$", ageMoves[[move]], "`")
    }
  }
  ageStep <- c(rootAge = 1, originAge = 1)
  ageHits <- 0 * ageStep
  par <- as.list(start)
  # Rows matched to the tips once, rather than on every likelihood call (#113);
  # tree moves keep each tip's label
  if (inherits(characters, "MkCharacters")) {
    characters <- .MatchTips(characters, tree[["tipLabel"]])
  }
  # Gamma rates among characters (#97): shape `alpha` in `par`, outside the
  # parameter sweep, the joint and shift moves and the frozen model
  gammaRates <- inherits(characters, "MkCharacters") &&
    characters[["nRateCat"]] > 1L
  alphaFree <- .CheckCharPriors(charPriors, priors, par, gammaRates)
  AlphaPrior <- if (alphaFree) charPriors[["alpha"]] else function(a) 0
  alphaStep <- 1
  alphaHits <- 0
  # Heat of the level being updated: with `charPower`, the power on the
  # character likelihood
  heat <- 1
  CharLL <- function(tr, paths, p, set, h = heat, power = charPower) {
    if (is.null(characters) || power == 0) {
      return(0)
    }
    lengths <- .CharacterLengths(tr, set[["grid"]][["x"]], paths, p[["rate"]],
                                 model[["gamma"]])
    h * power * if (gammaRates) {
      MkLikelihood(tr, characters, lengths, alpha = p[["alpha"]])
    } else {
      MkLikelihood(tr, characters, lengths, nState)
    }
  }
  # Persistent handle for MkCharacters partitions (dev/plans/mk-character-cache.md):
  # the partition Pruners live in an env installed into the package-scoped
  # .mkCharsCache slot (R/Characters.R), which .MkCharactersLogLik() reads when
  # the cpp engine is active.  The slot design (not a MkLikelihood() argument)
  # keeps cache reuse through CetMk-style wrappers that replace MkLikelihood
  # via assignInNamespace() and delegate to .mkOriginal().  on.exit() restores
  # the previous handle so nested TempoMCMC() calls do not share Pruners.
  useMkCharsCache <- inherits(characters, "MkCharacters") &&
    !isFALSE(getOption("EvoTempo.mkCharCache", TRUE)) &&
    identical(TempoEngine(getOption("EvoTempo.engine", "cpp")), "cpp")
  if (useMkCharsCache) {
    mkCharEnv <- new.env(parent = emptyenv())
    mkCharEnv[["ptr"]] <- NULL
    oldMkEnv <- .mkCharsCache[["env"]]
    .mkCharsCache[["env"]] <- mkCharEnv
    on.exit(.mkCharsCache[["env"]] <- oldMkEnv, add = TRUE)
  }
  if (is.null(resume)) {
    set <- .AddSlices(tree, .Precompute(tree, par, model), nSlice)
    msg <- .Messages(tree, set)
    draw <- .SampleTree(tree, set, msg)
    # `msg` is the upward pass at (`tree`, `set`), or NULL: the `tree` and
    # `joint` moves compute it when they need it, and a move that changes the
    # tree or the set discards it
    st <- list(tree = tree, par = par, set = set, msg = msg,
               paths = draw[["paths"]], bin = draw[["bin"]])
    # Scored even at power 0, so that invalid characters stop the run here
    startLL <- CharLL(tree, st[["paths"]], par, set, power = 1)
    st[["charLL"]] <- if (charPower == 0) 0 else charPower * startLL
    # A non-finite start would make every acceptance ratio non-finite (#98, R98-1)
    if (!is.finite(st[["charLL"]])) {
      stop("The character log-likelihood at the start is not finite (",
           startLL, "): check `start$rate` (and `start$alpha`); a very low ",
           "rate can underflow a character's likelihood in the C++ engine")
    }
    # Cached log augmented density of the current state: kept consistent with
    # (tree, set, paths, bin).  Each move updates it on acceptance, except that
    # path moves, which do not read it, leave it to the end of their run.
    st[["augLL"]] <- .LogAugmented(tree, set, st[["paths"]], st[["bin"]])
    # CharLL depends on paths through sum(exp(gamma * x[k]) * (hi - lo)) in
    # .CharacterLengths(); at gamma = 0 (or no characters) that sum collapses
    # to (top - bottom) per branch and does not depend on paths, so path /
    # tree / age moves can reuse st$charLL unless the tree itself changes
    # (tree/age moves rebuild it; path moves need no recomputation).
    gammaZero <- identical(model[["gamma"]], 0) || identical(model[["gamma"]], 0L)
    st[["charIndepOfPaths"]] <- is.null(characters) || gammaZero
    # Parameters whose proposal changes the character likelihood.  `rate` scales
    # .CharacterLengths linearly.  `s` enters through TempoGrid: x = s * z -
    # s^2 / 2, so when gamma != 0 the integrand exp(gamma * x[k]) changes with
    # s; at gamma = 0, s drops out.  lambda, mu, psi and theta do not enter
    # .CharacterLengths at all.  (This vector is read by Target() through
    # st$charLenAffected; `alpha` is handled by .AlphaMove outside the sweep.)
    st[["charLenAffected"]] <- if (is.null(characters)) character(0)
      else if (gammaZero) "rate"
      else c("rate", "s")
  } else {
    st <- resume[["st"]]
  }
  # Target(): under a parameter proposal only `par` (and so possibly `set`)
  # changes; `tree`, `paths` and `bin` are fixed, so when the set is reused
  # the augmented density is identical to `current` and need not be
  # recomputed.  CharLL depends on `tree`, `paths`, `model$gamma` and
  # `p$rate` only (.CharacterLengths = rate * integral(exp(gamma * x)); none
  # of lambda/mu/psi/theta/s enter), so a proposal that does not change
  # `rate` leaves CharLL untouched; ParameterSweep passes the proposed
  # parameter name so Target can reuse `current$charLL`.
  Target <- function(p, current, propParam = NULL) {
    sameSet <- .SameSet(current[["set"]], st[["tree"]], p)
    s <- if (sameSet) current[["set"]] else .Precompute(st[["tree"]], p, model)
    aug <- if (sameSet) current[["augLL"]]
      else .LogAugmented(st[["tree"]], s, st[["paths"]], st[["bin"]])
    cll <- if (!is.null(propParam) &&
                !(propParam %in% st[["charLenAffected"]])) current[["charLL"]]
      else CharLL(st[["tree"]], st[["paths"]], p, s)
    list(value = aug + cll, set = s, augLL = aug, charLL = cll)
  }
  step <- setNames(rep(1, length(priors)), names(priors))
  hits <- numeric(length(priors))
  jointStep <- step
  jointHits <- hits
  moveTry <- moveAcc <- setNames(numeric(length(moveNames) + 1L + alphaFree),
                                 c(moveNames, "parameters", if (alphaFree) "alpha"))
  burninAcceptance <- NULL
  tuneNames <- c("step", "hits", "jointStep", "jointHits", "ageStep", "ageHits",
                 "alphaStep", "alphaHits",
                 "moves", "moveTry", "moveAcc", "burninAcceptance")
  if (is.null(resume)) {
    mc3 <- if (nChain > 1) .Mc3Init(st, nChain, deltaHeat, mget(tuneNames), CharLL)
    done <- nSampled <- 0
  } else {
    mc3 <- resume[["mc3"]]
    list2env(resume[["tune"]], environment())
    done <- resume[["done"]]
    nSampled <- resume[["nSampled"]]
  }
  pathNodes <- .PathNodes(tree)
  # Multiples of `thin` that fall in earlier calls, and in this one
  nBefore <- max(done - burnin, 0) %/% thin
  nKeep <- (max(done - burnin, 0) + nIter) %/% thin - nBefore
  statNames <- c(names(.TreeStats(tree)), if (origin) c("originAge", "originBin"))
  # Log prior of a free start age, part of `logPost` (#56)
  AgePrior <- if (any(moves[names(ageMoves)] > 0)) {
    agePriors[[if (origin) "origin" else "root"]]
  } else {
    function(a) 0
  }
  alphaName <- if (gammaRates) "alpha"
  # `charLL` last, so that the other columns keep their places
  sampleNames <- c(names(priors), alphaName, "logPost", "rootBin", "meanX",
                   statNames, if (!is.null(characters)) "charLL")
  samples <- matrix(NA_real_, nKeep, length(sampleNames),
                    dimnames = list(NULL, sampleNames))
  occupancy <- matrix(NA_real_, nKeep, model[["nBin"]])
  branchX <- matrix(NA_real_, nKeep, length(pathNodes))
  records <- vector("list", nKeep)
  treeMoves <- c("nodeAge", "fossilAge", "slide", "fnpr", "saJump")
  # Character lengths below the root, for the clock statistics
  Below <- function(tr, gamma) {
    replace(.CharacterLengths(tr, st[["set"]][["grid"]][["x"]], st[["paths"]], 1,
                              gamma), tr[["root"]], 0)
  }
  free <- if (updateParameters) names(priors) else character(0)
  jointRuns <- updateParameters && length(priors) > 0
  level <- 1L
  nTurn <- if (is.null(resume)) burnin + nIter else nIter
  if (!is.null(resume)) {
    assign(".Random.seed", resume[["seed"]], envir = globalenv())
  }
  # Levels of the ladder take turns within an iteration, coldest first
  for (turn in seq_len(nTurn * nChain)) {
    i <- done + (turn - 1L) %/% nChain + 1L
    if (nChain > 1) {
      level <- (turn - 1L) %% nChain + 1L
      heat <- mc3[["heats"]][[level]]
      st <- mc3[["chain"]][[mc3[["slot"]][[level]]]]
      list2env(mc3[["tune"]][[level]], environment())
    }
    for (move in moveNames[moves > 0]) {
      for (rep in seq_len(.MoveCount(moves[[move]]))) {
        # Every move must leave the cached values current for the next one
        # (a no-op unless EVOTEMPO_CACHE_CHECK=1)
        .CacheCheck(st, model, characters, nState, gammaRates, heat * charPower)
        if (move == "shift") {
          res <- .ShiftMove(st, model, free, priors, nSlice, CharLL)
          st <- res[["state"]]
          moveTry[[move]] <- moveTry[[move]] + 1
          moveAcc[[move]] <- moveAcc[[move]] + res[["accepted"]]
          next
        }
        if (move %in% names(ageMoves)) {
          res <- .AgeMove(move, st, model, nSlice, CharLL,
                          agePriors[[ageMoves[[move]]]], ageStep[[move]])
          st <- res[["state"]]
          moveTry[[move]] <- moveTry[[move]] + 1
          moveAcc[[move]] <- moveAcc[[move]] + res[["accepted"]]
          ageHits[[move]] <- ageHits[[move]] + res[["accepted"]]
          next
        }
        if (move == "joint") {
          if (!updateParameters || !length(priors)) next
          res <- .JointSweep(st, priors, jointStep, model, nSlice, CharLL)
          jointHits <- jointHits + res[["accepted"]]
          moveTry[[move]] <- moveTry[[move]] + length(priors)
          moveAcc[[move]] <- moveAcc[[move]] + sum(res[["accepted"]])
          st <- res[["state"]]
          next
        }
        res <- if (move %in% treeMoves) {
          .TreeMove(move, st, CharLL)
        } else {
          .PathMove(move, st, CharLL)
        }
        st <- res[["state"]]
        moveTry[[move]] <- moveTry[[move]] + 1
        moveAcc[[move]] <- moveAcc[[move]] + res[["accepted"]]
      }
      if (is.null(st[["augLL"]])) {
        st[["augLL"]] <- .LogAugmented(st[["tree"]], st[["set"]], st[["paths"]],
                                       st[["bin"]])
      }
    }
    if (updateParameters && length(priors)) {
      current <- list(value = st[["augLL"]] + st[["charLL"]], set = st[["set"]],
                      augLL = st[["augLL"]], charLL = st[["charLL"]])
      sweep <- .ParameterSweep(st[["par"]], priors, step, current, Target)
      moveTry[["parameters"]] <- moveTry[["parameters"]] + length(priors)
      moveAcc[["parameters"]] <- moveAcc[["parameters"]] + sum(sweep[["accepted"]])
      hits <- hits + sweep[["accepted"]]
      if (any(sweep[["accepted"]])) {
        st[["par"]] <- sweep[["par"]]
        setChanged <- !.SameSet(st[["set"]], st[["tree"]], st[["par"]])
        if (setChanged) {
          st[["set"]] <- .AddSlices(st[["tree"]], sweep[["current"]][["set"]], nSlice)
          st["msg"] <- list(NULL)
          # New set -> recompute augmented density (paths, bin unchanged)
          st[["augLL"]] <- .LogAugmented(st[["tree"]], st[["set"]],
                                         st[["paths"]], st[["bin"]])
        }
        st[["charLL"]] <- CharLL(st[["tree"]], st[["paths"]], st[["par"]], st[["set"]])
      }
      if (i <= burnin && i %% 20 == 0) {
        step <- .Adapt(step, hits / 20)
        hits <- 0 * hits
        if (moves[["joint"]] > 0) {
          jointStep <- .Adapt(jointStep, jointHits / (20 * moves[["joint"]]))
          jointHits <- 0 * jointHits
        }
      }
    }
    if (alphaFree && updateParameters) {
      res <- .AlphaMove(st, alphaStep, AlphaPrior, CharLL)
      st <- res[["state"]]
      moveTry[["alpha"]] <- moveTry[["alpha"]] + 1
      moveAcc[["alpha"]] <- moveAcc[["alpha"]] + res[["accepted"]]
      alphaHits <- alphaHits + res[["accepted"]]
      if (i <= burnin && i %% 20 == 0) {
        alphaStep <- .Adapt(alphaStep, alphaHits / 20)
        alphaHits <- 0
      }
    }
    if (i <= burnin && i %% 20 == 0) {
      for (move in names(ageMoves)[moves[names(ageMoves)] > 0]) {
        ageStep[[move]] <- .Adapt(ageStep[[move]], ageHits[[move]] / (20 * moves[[move]]))
      }
      ageHits <- 0 * ageHits
    }
    if (i == burnin) {
      # Heated levels drop moves by the same rule, silently
      moves <- (if (level > 1) suppressWarnings else identity)(
        .DropMoves(moves, moveAcc, moveTry, minAcceptance, jointRuns)
      )
      burninAcceptance <- moveAcc / pmax(moveTry, 1)
      moveTry[] <- moveAcc[] <- 0
    }
    .CacheCheck(st, model, characters, nState, gammaRates, heat * charPower)
    if (nChain > 1) {
      mc3[["chain"]][[mc3[["slot"]][[level]]]] <- st
      mc3[["tune"]][[level]] <- mget(tuneNames)
      if (level < nChain) next
      if (i %% swapInterval == 0) {
        mc3 <- .SwapHeats(mc3, CharLL)
      }
      if (i == burnin) {
        mc3[["swapTry"]][] <- mc3[["swapAcc"]][] <- 0
      }
      # The cold level is the one sampled and returned
      heat <- mc3[["heats"]][[1]]
      st <- mc3[["chain"]][[mc3[["slot"]][[1]]]]
      list2env(mc3[["tune"]][[1]], environment())
    }
    j <- i - burnin
    if (j > 0 && j %% thin == 0) {
      row <- j / thin - nBefore
      tr <- st[["tree"]]
      summ <- .PathSummary(tr, st, .PathNodes(tr))
      x <- st[["set"]][["grid"]][["x"]]
      samples[row, ] <- c(
        unlist(st[["par"]][names(priors)]),
        if (gammaRates) st[["par"]][["alpha"]],
        st[["augLL"]] + st[["charLL"]] + .LogPrior(st[["par"]], priors) +
          AgePrior(.StartAge(tr)) +
          AlphaPrior(st[["par"]][["alpha"]]),
        st[["bin"]][[tr[["root"]]]], summ[["meanX"]],
        .TreeStats(tr, Below(tr, 1), Below(tr, -1)),
        if (origin) c(.StartAge(tr), .TopBin(tr, st[["bin"]], tr[["root"]])),
        if (!is.null(characters)) {
          if (charPower == 1) {
            st[["charLL"]]
          } else {
            CharLL(tr, st[["paths"]], st[["par"]], st[["set"]], power = 1)
          }
        })
      occupancy[row, ] <- summ[["occupancy"]]
      if (length(summ[["branchX"]]) == ncol(branchX)) {
        branchX[row, ] <- summ[["branchX"]]
      }
      if (!is.null(record)) {
        # list() keeps a NULL in its place
        records[row] <- list(.Record(record, st, nSampled + row))
      }
    }
  }
  c(
    list(
      samples = as.data.frame(samples), occupancy = occupancy, branchX = branchX,
      acceptance = moveAcc / pmax(moveTry, 1),
      burninAcceptance = burninAcceptance, moves = moves[moves > 0], state = st
    ),
    if (nChain > 1) list(heats = mc3[["heats"]], swaps = .SwapTable(mc3)),
    if (!is.null(record)) list(records = records),
    list(checkpoint = .Checkpoint(args, thin, st, mget(tuneNames), mc3,
                                  done + nTurn, nSampled + nKeep))
  )
}

# What TempoMCMC(resume = ) needs to go on as if it had not stopped: `st` and
# `mc3` as they are (after a tree move st$set is not that of st$tree; see
# .TreeMove()), with the counts that are reported per call set to zero
.Checkpoint <- function(args, thin, st, tune, mc3, done, nSampled) {
  Restart <- function(tune) {
    tune[["moveTry"]][] <- tune[["moveAcc"]][] <- 0
    tune["burninAcceptance"] <- list(NULL)
    tune
  }
  if (!is.null(mc3)) {
    mc3[["tune"]] <- lapply(mc3[["tune"]], Restart)
    mc3[["swapTry"]][] <- mc3[["swapAcc"]][] <- 0
  }
  structure(
    list(args = args, thin = thin, st = st, tune = Restart(tune), mc3 = mc3,
         done = done, nSampled = nSampled,
         seed = get(".Random.seed", envir = globalenv()),
         version = getNamespaceVersion("EvoTempo")),
    class = "TempoCheckpoint"
  )
}

.CheckRecord <- function(record) {
  if (is.null(record)) {
    return(invisible())
  }
  arguments <- if (is.function(record)) names(formals(args(record)))
  if (length(arguments) < 2L && !"..." %in% arguments) {
    stop("`record` must be a function of the state and the sample's number")
  }
}

# Calls `record` on the parts of the state that do not depend on how the
# sampler works.  The chain's random numbers, engine and character handle
# (which takes any characters scored for its own) are kept from it.
.Record <- function(record, st, i) {
  seed <- get(".Random.seed", envir = globalenv())
  engine <- options("EvoTempo.engine", "EvoTempo.mkCharCache")
  handle <- .mkCharsCache[["env"]]
  .mkCharsCache[["env"]] <- NULL
  on.exit({
    .mkCharsCache[["env"]] <- handle
    options(engine)
    assign(".Random.seed", seed, envir = globalenv())
  })
  record(st[c("tree", "par", "paths", "bin")], i)
}

# Checks the Gamma shape of the character model (#97): its start value, and
# its prior `charPriors$alpha`, if any; returns whether alpha is free
.CheckCharPriors <- function(charPriors, priors, par, gammaRates) {
  if (is.null(charPriors)) {
    charPriors <- list()
  }
  if (!is.list(charPriors) || length(setdiff(names(charPriors), "alpha")) ||
      length(charPriors) != sum(names(charPriors) %in% "alpha")) {
    stop("`charPriors` must be a list with at most an element `alpha`")
  }
  if ("alpha" %in% names(priors)) {
    stop("The prior of the Gamma shape `alpha` goes in `charPriors`, not `priors`")
  }
  if (!is.null(charPriors[["alpha"]]) && !is.function(charPriors[["alpha"]])) {
    stop("`charPriors$alpha` must be a function giving the log prior density ",
         "of alpha")
  }
  free <- is.function(charPriors[["alpha"]])
  if (!gammaRates) {
    if (free) {
      stop("`charPriors$alpha` needs `characters` from MkCharacters() with ",
           "`nRateCat` > 1")
    }
    return(FALSE)
  }
  alpha <- par[["alpha"]]
  if (!is.numeric(alpha) || length(alpha) != 1L || !isTRUE(is.finite(alpha) && alpha > 0)) {
    stop("`start$alpha` must give the shape of the Gamma rates among characters, ",
         "a positive number")
  }
  if (free && !is.finite(charPriors[["alpha"]](alpha))) {
    stop("`start$alpha` is outside the support of `charPriors$alpha`")
  }
  free
}

# Scale move on the Gamma shape alpha, on the characters' likelihood at the
# current tree, paths and rate (nothing else depends on alpha)
.AlphaMove <- function(st, step, prior, CharLL) {
  reject <- list(state = st, accepted = FALSE)
  proposal <- st[["par"]]
  factor <- exp(step * (stats::runif(1) - 0.5))
  proposal[["alpha"]] <- proposal[["alpha"]] * factor
  lp <- prior(proposal[["alpha"]])
  if (!is.finite(lp)) {
    return(reject)
  }
  charLL <- CharLL(st[["tree"]], st[["paths"]], proposal, st[["set"]])
  logRatio <- charLL - st[["charLL"]] + lp - prior(st[["par"]][["alpha"]]) +
    log(factor)
  if (is.finite(logRatio) && log(stats::runif(1)) < logRatio) {
    st[["par"]] <- proposal
    st[["charLL"]] <- charLL
    return(list(state = st, accepted = TRUE))
  }
  reject
}

# Whole-tree draws (`tree`, `joint`) that the characters reject are dropped
# after burn-in, unless too few were tried to tell, or unless no other move
# would then update every path and node bin: `node` alone moves the root bin,
# and `tip` alone the tip bins.  The worse move goes first, so that if only
# one can go, the better one stays.
.DropMoves <- function(moves, moveAcc, moveTry, minAcceptance, jointRuns,
                       minTries = 100) {
  acc <- moveAcc[c("tree", "joint")] / pmax(moveTry[c("tree", "joint")], 1)
  for (move in names(sort(acc))) {
    failed <- moveTry[[move]] >= minTries && acc[[move]] < minAcceptance
    if (moves[[move]] == 0 || !failed) next
    other <- setdiff(c("tree", if (jointRuns) "joint"), move)
    rate <- signif(acc[[move]], 2)
    if (any(moves[other] > 0) || all(moves[c("node", "tip")] > 0)) {
      moves[[move]] <- 0
      warning(
        "`", move, "` dropped after burn-in: acceptance ", rate,
        " < `minAcceptance`", call. = FALSE
      )
    } else {
      warning(
        "`", move, "` kept despite burn-in acceptance ", rate,
        ", as no other move updates every path; add `node` and `tip`",
        call. = FALSE
      )
    }
  }
  # Return:
  moves
}

#' Default move schedule of TempoMCMC()
#'
#' Move counts per iteration for [TempoMCMC()], following the mixing study of
#' issue #19 (`dev/mixing/README.md`).
#'
#' Without characters, or with \eqn{\gamma = 0} (when the characters do not
#' depend on the paths), the schedule is one whole-tree draw (`tree`), two
#' each of `node`, `tip` and `branch`, one `joint` sweep and one `shift`.
#' With characters that depend on tempo, whole-tree draws from the frozen
#' model are almost never accepted, so `tree` and `joint` are omitted, and
#' `node`, `tip` and `branch` moves are run for a fraction `local` of the
#' internal nodes, the tips with paths and the branches with paths
#' respectively (rounded up), with one `shift`.
#' Tree moves (`nodeAge`, `fossilAge`, `slide`, `fnpr`, `saJump`) are not included;
#' add them to the returned vector.
#'
#' @param tree A [`TempoTree`][TempoTree()], or a tree that it accepts.
#' @param characters Optional matrix of character states, or characters
#' from [MkCharacters()], as for [TempoMCMC()].
#' @param model Optional [`DCETModel`][DCETModel()]; only its `gamma` is used.
#' @param local Numeric giving the number of each local path move per
#' iteration, as a fraction of the elements it updates.
#' @returns `TempoMoves()` returns a named numeric vector of move counts, for
#' the `moves` argument of [TempoMCMC()].
#' @examples
#' tree <- structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
#'                        edge.length = c(1, 2, 2, 3), tip.label = c("a", "b", "c"),
#'                        Nnode = 2), class = "phylo")
#' TempoMoves(tree)
#' TempoMoves(tree, characters = matrix(c(0, 1, 1), 3))
#' c(TempoMoves(tree), nodeAge = 2, slide = 1)
#' @family dCET inference
#' @export
TempoMoves <- function(tree, characters = NULL, model = NULL, local = 0.25) {
  if (!is.numeric(local) || !isTRUE(is.finite(local) & local > 0)) {
    stop("`local` must be a single positive number")
  }
  tree <- TempoTree(tree)
  scored <- !is.null(characters) && .NCharacters(characters) > 0 &&
    (is.null(model) || model[["gamma"]] != 0)
  if (!scored) {
    return(c(tree = 1, node = 2, tip = 2, branch = 2, joint = 1, shift = 1))
  }
  nodes <- .PathNodes(tree)
  c(node = ceiling(local * length(tree[["postorder"]])),
    tip = ceiling(local * sum(nodes <= tree[["nTip"]])),
    branch = ceiling(local * length(nodes)),
    shift = 1)
}

# Number of repeats of a move this iteration: a fractional count n + f gives n,
# or n + 1 with probability f, independently of the state
.MoveCount <- function(n) {
  if (n == floor(n)) {
    return(n)
  }
  floor(n) + (stats::runif(1) < n - floor(n))
}

# Shift move (#19; dev/mixing/README.md): every bin moves by m = +/-1, so the
# log-tempo moves by d = m h s everywhere, and each free parameter p that
# tempo scales is multiplied by exp(-e_p d).  The map is a bijection with
# inverse the shift by -m, its Jacobian in natural scale is prod p' / p, and
# with `rate` free (or gamma = 0) the character lengths, and so the character
# likelihood, are unchanged exactly, so the stored value is kept.  A shift
# that would leave the grid is rejected; so would its reverse.
.ShiftMove <- function(st, model, free, priors, nSlice, CharLL) {
  reject <- list(state = st, accepted = FALSE)
  m <- if (stats::runif(1) < 0.5) -1L else 1L
  new <- .Shifted(st, m, model, free)
  if (is.null(new)) {
    return(reject)
  }
  tree <- st[["tree"]]
  joint <- attr(priors, "joint")
  logPrior <- if (is.null(joint)) {
    sum(vapply(new[["comp"]], function(p) {
      priors[[p]](new[["par"]][[p]]) - priors[[p]](st[["par"]][[p]])
    }, 0))
  } else {
    joint(new[["par"]]) - joint(st[["par"]])
  }
  if (!is.finite(logPrior)) {
    return(reject)
  }
  same <- .SameSet(st[["set"]], tree, new[["par"]])
  set <- if (same) {
    st[["set"]]
  } else {
    tryCatch(.Precompute(tree, new[["par"]], model),
             infeasibleProposal = function(e) NULL)
  }
  if (is.null(set)) {
    return(reject)
  }
  invariant <- model[["gamma"]] == 0 || "rate" %in% new[["comp"]]
  charLL <- if (invariant) {
    st[["charLL"]]
  } else {
    CharLL(tree, new[["paths"]], new[["par"]], set)
  }
  newAug <- .LogAugmented(tree, set, new[["paths"]], new[["bin"]])
  # Fallback for callers that didn't initialise st$augLL (external test harnesses
  # that build st by hand instead of through TempoMCMC()).
  oldAug <- st[["augLL"]]
  if (is.null(oldAug)) {
    oldAug <- .LogAugmented(tree, st[["set"]], st[["paths"]], st[["bin"]])
  }
  logRatio <- newAug + charLL - oldAug - st[["charLL"]] +
    logPrior + new[["logJac"]]
  if (is.finite(logRatio) && log(stats::runif(1)) < logRatio) {
    if (!same) {
      st[["set"]] <- .AddSlices(tree, set, nSlice)
      st["msg"] <- list(NULL)
    }
    st[["par"]] <- new[["par"]]
    st[["bin"]] <- new[["bin"]]
    st[["paths"]] <- new[["paths"]]
    st[["charLL"]] <- charLL
    st[["augLL"]] <- newAug
    return(list(state = st, accepted = TRUE))
  }
  reject
}

# The state shifted by m bins, with the free parameters in `free` that tempo
# scales compensated; NULL if a bin would leave the grid.  Returns the new
# parameters, bins and paths, the compensated parameters `comp` and the log
# Jacobian (in natural scale) of the map.
.Shifted <- function(st, m, model, free) {
  nodes <- .PathNodes(st[["tree"]])
  bin <- st[["bin"]]
  paths <- st[["paths"]]
  used <- bin > 0
  allBins <- c(bin[used], unlist(lapply(paths[nodes], `[[`, "k")))
  if (any(allBins + m < 1L | allBins + m > model[["nBin"]])) {
    return(NULL)
  }
  d <- m * st[["set"]][["grid"]][["h"]] * st[["par"]][["s"]]
  expo <- c(rate = model[["gamma"]], lambda = model[["beta"]], mu = model[["beta"]],
            psi = model[["delta"]], theta = model[["alpha"]])
  comp <- intersect(names(expo)[expo != 0], free)
  par <- st[["par"]]
  for (p in comp) {
    par[[p]] <- par[[p]] * exp(-expo[[p]] * d)
  }
  bin[used] <- bin[used] + m
  for (v in nodes) {
    paths[[v]][["k"]] <- paths[[v]][["k"]] + m
  }
  list(par = par, bin = bin, paths = paths, comp = comp,
       logJac = -sum(expo[comp]) * d)
}

# Joint parameter-path moves: for each free parameter, propose a new value and
# redraw every path by FFBS under it.  Because exact / proposal = frozen
# likelihood x exact-to-frozen weight, the acceptance ratio needs no proposal
# density for the paths; the move mixes like MCMC on the marginal likelihood.
.JointSweep <- function(st, priors, step, model, nSlice, CharLL,
                        Draw = .SampleTree) {
  joint <- attr(priors, "joint")
  tree <- st[["tree"]]
  nodes <- .PathNodes(tree)
  accepted <- setNames(logical(length(priors)), names(priors))
  Value <- function(set, msg, paths, charLL) {
    .FrozenLikelihood(tree, set, msg, set[["joint"]]) +
      .LogWeight(tree, set, msg, paths, nodes) + charLL
  }
  if (is.null(st[["msg"]])) {
    st[["msg"]] <- .Messages(tree, st[["set"]])
  }
  current <- Value(st[["set"]], st[["msg"]], st[["paths"]], st[["charLL"]])
  for (p in names(priors)) {
    proposal <- st[["par"]]
    factor <- exp(step[[p]] * (stats::runif(1) - 0.5))
    proposal[[p]] <- proposal[[p]] * factor
    lp <- if (is.null(joint)) priors[[p]](proposal[[p]]) else joint(proposal)
    if (!is.finite(lp)) {
      next
    }
    draw <- tryCatch({
      if (.SameSet(st[["set"]], tree, proposal)) {
        # `rate` does not enter the frozen model: only the paths are redrawn
        set <- st[["set"]]
        msg <- st[["msg"]]
      } else {
        set <- .AddSlices(tree, .Precompute(tree, proposal, model), nSlice)
        msg <- .Messages(tree, set)
      }
      Draw(tree, set, msg)
    }, infeasibleProposal = function(e) NULL)
    if (is.null(draw)) {
      next
    }
    charLL <- CharLL(tree, draw[["paths"]], proposal, set)
    candidate <- Value(set, msg, draw[["paths"]], charLL)
    oldLp <- if (is.null(joint)) {
      priors[[p]](st[["par"]][[p]])
    } else {
      joint(st[["par"]])
    }
    logRatio <- candidate + lp - current - oldLp + log(factor)
    if (is.finite(logRatio) && log(stats::runif(1)) < logRatio) {
      st[["par"]] <- proposal
      st[["set"]] <- set
      st[["msg"]] <- msg
      st[["paths"]] <- draw[["paths"]]
      st[["bin"]] <- draw[["bin"]]
      st[["charLL"]] <- charLL
      current <- candidate
      accepted[[p]] <- TRUE
    }
  }
  if (any(accepted)) {
    st[["augLL"]] <- .LogAugmented(st[["tree"]], st[["set"]], st[["paths"]],
                                   st[["bin"]])
  }
  list(state = st, accepted = accepted)
}

# One tree move, accepted on the exact target.  Both sides of the ratio are
# evaluated on st$set, and an accepted move keeps it: the E grid of that set
# has the ages at which it was built among its points, so E and G at the new
# ages are interpolated, and the stored augLL differs from its value on a
# rebuilt set by that error (see .kStaleSetTolerance) until a later move
# rebuilds the set.  .AgeMove() must rebuild, as the start age bounds the
# slices.
.TreeMove <- function(move, st, CharLL) {
  tree <- st[["tree"]]
  set <- st[["set"]]
  prop <- tryCatch(.ProposeTreeMove(move, tree, set, st),
                   infeasibleProposal = function(e) NULL)
  if (is.null(prop)) {
    return(list(state = st, accepted = FALSE))
  }
  newTree <- prop[["tree"]]
  # Outside the handler: a proposal's character lengths are finite and >= 0
  # (rate x exp(gamma x) x non-negative dwell times), so MkLikelihood()'s
  # branch-length error would signal a defect, not an infeasible proposal
  newChar <- CharLL(newTree, prop[["paths"]], st[["par"]], set)
  nBif <- function(tr) sum(!tr[["sampled"]])
  newAug <- .LogAugmented(newTree, set, prop[["paths"]], prop[["bin"]])
  oldAug <- st[["augLL"]]
  if (is.null(oldAug)) {
    oldAug <- .LogAugmented(tree, set, st[["paths"]], st[["bin"]])
  }
  logRatio <- newAug - oldAug +
    (nBif(newTree) - nBif(tree)) * log(2) + newChar - st[["charLL"]] +
    prop[["logHastings"]]
  if (is.finite(logRatio) && log(stats::runif(1)) < logRatio) {
    st[["tree"]] <- newTree
    st[["paths"]] <- prop[["paths"]]
    st[["bin"]] <- prop[["bin"]]
    st[["charLL"]] <- newChar
    st["msg"] <- list(NULL)
    st[["augLL"]] <- newAug
    return(list(state = st, accepted = TRUE))
  }
  list(state = st, accepted = FALSE)
}

# Move of the start age (`rootAge` with start = "root", `originAge` with an
# origin): the distance from the start to its older child is scaled by
# exp(step (U - 1/2)); the frozen model is rebuilt at the new tree (its E grid
# and slices end at the start age); the paths on the branches from the start
# (the root's two daughters, or the stem) are redrawn as frozen bridges
# between their fixed end bins.  Accepted on the exact target, which includes
# the survival conditioning at the new start age, with the age prior, the
# Jacobian of the scaling and the bridge densities under the frozen model of
# each state in the Hastings ratio.
.AgeMove <- function(move, st, model, nSlice, CharLL, prior, step) {
  reject <- list(state = st, accepted = FALSE)
  tree <- st[["tree"]]
  root <- tree[["root"]]
  par <- st[["par"]]
  oldAge <- .StartAge(tree)
  newTree <- tree
  factor <- exp(step * (stats::runif(1) - 0.5))
  if (move == "rootAge") {
    nodes <- tree[["kids"]][root - tree[["nTip"]], ]
    bottom <- max(tree[["age"]][nodes])
    newTree[["age"]][root] <- bottom + (oldAge - bottom) * factor
  } else {
    nodes <- root
    newTree[["stem"]] <- tree[["stem"]] * factor
  }
  newAge <- .StartAge(newTree)
  logPrior <- prior(newAge) - prior(oldAge)
  if (!is.finite(logPrior)) {
    return(reject)
  }
  prop <- tryCatch({
    # The reverse move would draw from a frozen model built afresh at the
    # current tree.  The bridges cross few slices: only those are computed
    # here, and the rest of the new set's if the move is accepted.
    oldSet <- if (.SameSet(st[["set"]], tree, par)) {
      st[["set"]]
    } else {
      .AddSlices(tree, .Precompute(tree, par, model), nSlice,
                 .BranchSlices(tree, nSlice, nodes))
    }
    set <- .AddSlices(newTree, .Precompute(newTree, par, model), nSlice,
                      .BranchSlices(newTree, nSlice, nodes))
    list(oldSet = oldSet, set = set,
         fwd = .DrawBridges(newTree, set, nodes, st[["bin"]], st[["paths"]]))
  }, infeasibleProposal = function(e) NULL)
  if (is.null(prop)) {
    return(reject)
  }
  set <- prop[["set"]]
  newPaths <- prop[["fwd"]][["paths"]]
  # Outside the handler for the reason given in .TreeMove()
  newChar <- CharLL(newTree, newPaths, par, set)
  # Reuse cached oldAugLL when oldSet is identical to st$set (the SameSet case;
  # otherwise oldSet was rebuilt afresh at the same par/tree and matches
  # numerically, but we recompute to stay bit-identical to the original code)
  oldAug <- if (identical(prop[["oldSet"]], st[["set"]]) &&
                !is.null(st[["augLL"]])) {
    st[["augLL"]]
  } else {
    .LogAugmented(tree, prop[["oldSet"]], st[["paths"]], st[["bin"]])
  }
  newAug <- .LogAugmented(newTree, set, newPaths, st[["bin"]])
  logRatio <- newAug - oldAug + newChar - st[["charLL"]] + logPrior + log(factor) +
    .LogBridges(tree, prop[["oldSet"]], nodes, st[["paths"]]) - prop[["fwd"]][["logQ"]]
  if (is.finite(logRatio) && log(stats::runif(1)) < logRatio) {
    st[["tree"]] <- newTree
    st[["set"]] <- .CompleteSlices(set)
    st["msg"] <- list(NULL)
    st[["paths"]] <- newPaths
    st[["charLL"]] <- newChar
    st[["augLL"]] <- newAug
    return(list(state = st, accepted = TRUE))
  }
  reject
}

# A sampled ancestor at the root needs the stem above it, from an origin, to
# carry a path; with a crown start TreeLikelihood() rejects it, and the
# samplers must too (#55, #112)
.NoRootAncestor <- function(tree) {
  if (!.Origin(tree) && tree[["sampled"]][tree[["root"]] - tree[["nTip"]]]) {
    stop("A sampled ancestor at the root needs `start = \"origin\"`")
  }
  # Return:
  tree
}

# Dwell per bin, and time-averaged log-tempo per branch and overall
.PathSummary <- function(tree, st, pathNodes = .PathNodes(tree)) {
  age <- tree[["age"]]
  x <- st[["set"]][["grid"]][["x"]]
  nBin <- length(x)
  occupancy <- numeric(nBin)
  branchX <- numeric(length(pathNodes))
  for (i in seq_along(pathNodes)) {
    v <- pathNodes[[i]]
    int <- .Intervals(st[["paths"]][[v]], .TopAge(tree, v), age[[v]])
    dwell <- int[["hi"]] - int[["lo"]]
    grouped <- rowsum(dwell, int[["bin"]])
    idx <- as.integer(rownames(grouped))
    occupancy[idx] <- occupancy[idx] + grouped[, 1]
    branchX[i] <- sum(dwell * x[int[["bin"]]]) / sum(dwell)
  }
  list(occupancy = occupancy, branchX = branchX,
       meanX = sum(occupancy * x) / sum(occupancy))
}

# Transfer of a branch with pieces `pc`, scaled to a maximum of 1: row from a
# fixed top bin, or column to a fixed end bin
.TransferRow <- function(set, pc, top) {
  if (.UseCpp()) {
    return(.TransferCpp(set, pc, top, TRUE))
  }
  .Transfer(set, pc, top, TRUE)[["r"]]
}

.TransferCol <- function(set, pc, end) {
  if (.UseCpp()) {
    return(.TransferCpp(set, pc, end, FALSE))
  }
  .Transfer(set, pc, end, FALSE)[["r"]]
}

.PathKids <- function(tree, v) {
  nTip <- tree[["nTip"]]
  kids <- tree[["kids"]][v - nTip, ]
  kids[!(kids <= nTip & tree[["tipType"]][pmin(kids, nTip)] == "ancestor")]
}

# One path move; returns the new state and whether it was accepted
.PathMove <- function(move, st, CharLL) {
  tree <- st[["tree"]]
  set <- st[["set"]]
  msg <- st[["msg"]]
  nTip <- tree[["nTip"]]
  parent <- tree[["parent"]]
  bin <- st[["bin"]]
  paths <- st[["paths"]]
  nodes <- .PathNodes(tree)
  proposal <- tryCatch({
    switch(
      move,
      tree = {
        if (is.null(msg)) {
          # The upward pass, kept until the tree or the set changes
          msg <- .Messages(tree, set)
          st[["msg"]] <- msg
        }
        draw <- .SampleTree(tree, set, msg)
        changed <- nodes
        newPaths <- draw[["paths"]]
        newBin <- draw[["bin"]]
      },
      tip = {
        tips <- nodes[nodes <= nTip]
        v <- tips[[.Sample1(rep(1, length(tips)))]]
        draw <- .SampleTip(tree, set, v, bin[[parent[[v]]]])
        changed <- v
        newPaths <- paths
        newPaths[[v]] <- draw
        newBin <- bin
        newBin[v] <- draw[["k"]][[length(draw[["k"]])]]
      },
      branch = {
        v <- nodes[[.Sample1(rep(1, length(nodes)))]]
        changed <- v
        newPaths <- paths
        newPaths[[v]] <- .SampleBranch(set, .Pieces(tree, set, v), NULL,
                                       .TopBin(tree, bin, v), bin[[v]])
        newBin <- bin
      },
      node = {
        # Internal nodes, and with an origin the origin bin
        internal <- tree[["postorder"]]
        origin <- .Origin(tree)
        root <- tree[["root"]]
        pick <- .Sample1(rep(1, length(internal) + origin))
        newBin <- bin
        newPaths <- paths
        startW <- set[["prior"]] / (if (set[["joint"]]) set[["survive"]] else 1)
        if (pick > length(internal)) {
          top <- length(bin)
          pcRoot <- .Pieces(tree, set, root)
          newBin[top] <- .Sample1(startW * .TransferCol(set, pcRoot, bin[[root]]))
          changed <- root
          newPaths[[root]] <- .SampleBranch(set, pcRoot, NULL, newBin[[top]],
                                            bin[[root]])
        } else {
          v <- internal[[pick]]
          kids <- .PathKids(tree, v)
          changed <- c(if (v != root || origin) v, kids)
          # Pieces of the branches at v, in the order of `changed`
          pcs <- lapply(changed, function(u) .Pieces(tree, set, u))
          PiecesOf <- function(u) pcs[[match(u, changed)]]
          w <- if (v == root && !origin) {
            startW
          } else if (tree[["sampled"]][v - nTip]) {
            set[["psi"]] * .TransferRow(set, PiecesOf(v), .TopBin(tree, bin, v))
          } else {
            set[["lambda"]] * .TransferRow(set, PiecesOf(v), .TopBin(tree, bin, v))
          }
          for (kid in kids) {
            w <- w * .TransferCol(set, PiecesOf(kid), bin[[kid]])
          }
          newBin[v] <- .Sample1(w)
          sa <- tree[["kids"]][v - nTip, ]
          newBin[sa[sa <= nTip & tree[["tipType"]][pmin(sa, nTip)] == "ancestor"]] <- newBin[v]
          for (u in changed) {
            newPaths[[u]] <- .SampleBranch(set, PiecesOf(u), NULL,
                                           .TopBin(tree, newBin, u), newBin[[u]])
          }
        }
      }
    )
    TRUE
  }, infeasibleProposal = function(e) NULL)
  if (is.null(proposal)) {
    return(list(state = st, accepted = FALSE))
  }
  # .CharacterLengths = rate * integral(exp(gamma * x)); when gamma = 0 (or
  # there are no characters) path changes do not change CharLL at all.
  newChar <- if (isTRUE(st[["charIndepOfPaths"]]) && !is.null(st[["charLL"]]))
    st[["charLL"]] else CharLL(tree, newPaths, st[["par"]], set)
  logRatio <- .LogWeight(tree, set, msg, newPaths, changed) -
    .LogWeight(tree, set, msg, paths, changed) + newChar - st[["charLL"]]
  if (is.finite(logRatio) && log(stats::runif(1)) < logRatio) {
    st[["paths"]] <- newPaths
    st[["bin"]] <- newBin
    st[["charLL"]] <- newChar
    # No path move reads it: TempoMCMC() computes it after the last repeat
    st["augLL"] <- list(NULL)
    return(list(state = st, accepted = TRUE))
  }
  list(state = st, accepted = FALSE)
}

#' Stochastic mapping of tempo paths
#'
#' Draws tempo paths on every branch of a fixed time tree from the frozen
#' tree-conditional law used as a proposal by [TempoMCMC()], with importance
#' weights that correct them to the exact law.
#'
#' @inheritParams TempoMCMC
#' @param par Named list giving all parameters.
#' @param n Integer giving the number of draws.
#' @returns `SampleTempoPaths()` returns a list with elements `occupancy`,
#' `branchX` and `meanX` (as in [TempoMCMC()], one row or element per draw),
#' `logWeight` (log importance weight of each draw), and `logLik`, the
#' importance-sampling estimate of the log marginal likelihood.
#' @examples
#' tree <- structure(list(edge = rbind(c(4, 5), c(5, 1), c(5, 2), c(4, 3)),
#'                        edge.length = c(1, 2, 2, 3), tip.label = c("a", "b", "c"),
#'                        Nnode = 2), class = "phylo")
#' set.seed(1)
#' maps <- SampleTempoPaths(tree, list(lambda = 0.5, mu = 0.2, theta = 0.1, s = 1),
#'                          DCETModel(nBin = 11, zRange = c(-2, 2)), n = 5,
#'                          nSlice = 4)
#' maps$logLik
#' @family dCET inference
#' @export
SampleTempoPaths <- function(tree, par, model, n, nSlice = 20,
                             engine = getOption("EvoTempo.engine", "cpp")) {
  old <- options(EvoTempo.engine = TempoEngine(engine))
  on.exit(options(old))
  tree <- .NoRootAncestor(.ForModel(TempoTree(tree), model))
  set <- .AddSlices(tree, .Precompute(tree, as.list(par), model), nSlice)
  msg <- .Messages(tree, set)
  pathNodes <- .PathNodes(tree)
  draws <- lapply(seq_len(n), function(i) {
    d <- .SampleTree(tree, set, msg)
    st <- list(set = set, paths = d[["paths"]], bin = d[["bin"]])
    c(.PathSummary(tree, st, pathNodes),
      logWeight = .LogWeight(tree, set, msg, d[["paths"]], pathNodes))
  })
  logWeight <- vapply(draws, `[[`, 0, "logWeight")
  top <- max(logWeight)
  list(occupancy = do.call(rbind, lapply(draws, `[[`, "occupancy")),
       branchX = do.call(rbind, lapply(draws, `[[`, "branchX")),
       meanX = vapply(draws, `[[`, 0, "meanX"),
       logWeight = logWeight,
       logLik = .FrozenLikelihood(tree, set, msg, model[["joint"]]) + top +
         log(mean(exp(logWeight - top))))
}
