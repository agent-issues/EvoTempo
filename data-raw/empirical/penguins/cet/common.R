# Penguin CET pipeline: definitions shared by run-chain.R, bayes-factors.R and
# summarise.R.  Source from the package root after loading EvoTempo.
#
# The engine (EvoTempo on origin-root-age-18, PR #43) lacks four things this
# empirical analysis needs; as in rung 7 (data-raw/rung7-power.R), this file
# rebinds two functions inside the EvoTempo namespace for the duration of a
# run, without changing the package:
#
# 1. MkLikelihood() takes one number of states for all characters, and no
#    ascertainment correction.  The penguin matrix has partitions with K = 2-7
#    states and only variable characters, so the rebound MkLikelihood() scores
#    each K-partition separately and applies the Mkv correction (Lewis 2001)
#    per missing-data pattern, as RevBayes dnPhyloCTMC(coding = "variable")
#    does (#65): for each partition and each distinct set of observed tips
#    among its characters, log L - n_pattern log(1 - K P(all observed tips in
#    state 0)), with P from a constant dummy column in which the unobserved
#    tips are unknown (ConstantPatternLogLik()).  Under symmetric Mk with a
#    uniform root, P(all observed tips in state j) is the same for every j.
#    `.cet$mkv = "allTips"` (environment CET_MKV; part of the chain label
#    and checkpoint, see run-chain.R) restores the earlier
#    variant (one constant column with every tip observed, which
#    under-corrects when tips are missing); "none" drops the correction.  The rebound function also raises the
#    character likelihood, correction included, to a power (`.cet$power`)
#    for character-power stepping-stone runs.  It applies only to character
#    matrices that carry the attributes "parts" and "mkv" (from
#    LoadPenguins()).
# 2. TempoMCMC() returns no per-sample trees or states.  The rebound
#    .TreeStats(), which TempoMCMC() calls at every stored sample, reads the
#    chain state `st` from its caller's frame and records the tree (Newick),
#    the state (tree, parameters, paths, bins) and the character
#    log-likelihood.
# 3. TempoMCMC() cannot checkpoint or resume.  The same hook captures, at
#    every stored sample, everything that the sampling phase carries from one
#    iteration to the next (st, step sizes, move counts, the RNG state); on
#    the first call of a run (TempoMCMC() calls .TreeStats() once before its
#    loop) it can inject a captured state, so a chain runs as a series of
#    segments that continue each other exactly (run-chain.R; tested in
#    smoke.sh).  With Metropolis-coupled chains it captures and injects
#    TempoMCMC()'s `mc3` too (every level's state and tuning).
# 4. Priors are independent per parameter, so the FBD prior of the source
#    analysis (on net diversification, turnover and sampling proportion) cannot
#    be expressed; independent priors on lambda, mu, psi are used instead, and
#    the RevBayes morphology-only comparator uses the same ones.
# See the engine issues linked from README.md.
suppressMessages(library(ape))
.ns <- asNamespace("EvoTempo")
.cet <- new.env()
.cet$power <- 1
.cet$mkv <- Sys.getenv("CET_MKV", "pattern")
stopifnot("CET_MKV must be \"pattern\", \"allTips\" or \"none\"" =
            .cet$mkv %in% c("pattern", "allTips", "none"))
# Label suffix of a non-default Mkv variant (run-chain.R, bayes-factors.R,
# check-smoke.R): "" for the default, "_mkv<variant>" otherwise (#74)
MkvSuffix <- function(mkv = .cet$mkv) if (mkv == "pattern") "" else paste0("_mkv", mkv)
.cet$records <- list()
.cet$resume <- NULL
.cet$captured <- NULL
.cet$injected <- FALSE
if (!exists(".mkOriginal")) {
  .mkOriginal <- get("MkLikelihood", .ns)
  .statsOriginal <- get(".TreeStats", .ns)
}

PartitionedMk <- function(tree, characters, lengths, nState = 2L,
                          engine = getOption("EvoTempo.engine", "cpp"),
                          power = .cet$power, mkv = .cet$mkv) {
  parts <- attr(characters, "parts")
  if (is.null(parts)) {
    return(.mkOriginal(tree, characters, lengths, nState, engine))
  }
  if (power == 0) {
    return(0)
  }
  tree <- TempoTree(tree)
  pat <- attr(characters, "mkv")
  oneCall <- NULL
  if (.hasMkSet && mkv == "pattern" && identical(engine, "cpp") && !is.null(pat) &&
      !isFALSE(getOption("EvoTempo.mkCache"))) {
    # Every partition and constant-pattern matrix in one C++ call; the values,
    # and the order in which they are combined, are those of the route below
    s <- MkSetFor(parts, pat, tree[["nTip"]])
    checking <- !Sys.getenv("EVOTEMPO_MK_CACHE_CHECK") %in% c("", "0")
    v <- if (checking) {
      # The handle against the matrices and numbers of states of this call
      kU <- unique(pat$k)
      .mkSetLogLik(s$set, tree, lengths,
                   c(lapply(parts, function(p) p$x), unname(pat$const[as.character(kU)])),
                   as.integer(c(vapply(parts, function(p) p$k, 0), kU)))
    } else {
      .mkSetLogLik(s$set, tree, lengths)
    }
    ll <- 0
    for (i in s$part) {
      ll <- ll + v[[i]]
    }
    oneCall <- power * (ll + -sum(pat$count * log1p(-pat$k * exp(v[s$pattern]))))
    if (!checking) {
      return(oneCall)
    }
  }
  ll <- 0
  for (p in parts) {
    ll <- ll + .mkOriginal(tree, p$x, lengths, p$k, engine)
  }
  ll <- ll + switch(
    mkv,
    pattern = {
      # Without the attribute, ConstantPatternLogLik() would return numeric(0)
      # and the correction would silently become 0 (#74)
      stopifnot("characters with \"parts\" need the \"mkv\" attribute (MkvPatterns())" =
                  !is.null(pat))
      -sum(pat$count * log1p(-pat$k * exp(PatternLogLik(tree, pat, lengths, engine))))
    },
    allTips = -sum(vapply(parts, function(p) {
      ncol(p$x) * log1p(-p$k * exp(.mkOriginal(tree, p$const, lengths, p$k, engine)))
    }, 0)),
    none = 0,
    stop("`.cet$mkv` must be \"pattern\", \"allTips\" or \"none\""))
  # Under EVOTEMPO_MK_CACHE_CHECK both routes run: this also checks the handle's
  # index maps (MkSetFor()), which the C++ check cannot see
  if (!is.null(oneCall) && !identical(oneCall, power * ll)) {
    stop("the character likelihood in one call (", format(oneCall, digits = 17),
         ") differs from one call per matrix (", format(power * ll, digits = 17), ")")
  }
  power * ll
}

# Handle (.MkSet(), #110) to the cached pruners of the partitions `parts` and of
# the constant-pattern matrices of `pat`, one per K; kept with the attributes it
# was built from, and rebuilt when PartitionedMk() is given others.  `part` and
# `pattern` index the values of .MkSetLogLik(): one per partition, then one per
# pattern, in the order of `pat$k`.  Builds without .MkSet() use the route of
# one call per matrix.
.hasMkSet <- exists(".MkSetLogLik", .ns)
if (.hasMkSet) {
  .mkSetLogLik <- get(".MkSetLogLik", .ns)
}
MkSetFor <- function(parts, pat, nTip) {
  s <- .cet$mkSet
  if (is.null(s) || !identical(s$parts, parts) || !identical(s$pat, pat)) {
    kU <- unique(pat$k)
    pattern <- integer(length(pat$k))
    at <- length(parts)
    for (k in kU) {
      i <- which(pat$k == k)
      pattern[i] <- at + seq_along(i)
      at <- at + length(i)
    }
    s <- list(
      parts = parts, pat = pat, part = seq_along(parts), pattern = pattern,
      set = get(".MkSet", .ns)(
        nTip, c(lapply(parts, `[[`, "x"), unname(pat$const[as.character(kU)])),
        c(vapply(parts, `[[`, 0, "k"), kU),
        rep(c(FALSE, TRUE), c(length(parts), length(kU)))
      )
    )
    .cet$mkSet <- s
  }
  s
}

# Distinct missing-data patterns within each K-partition: for every pattern,
# K, the tips observed (logical, one row per tip) and the number of
# characters that share it
MkvPatterns <- function(x, nState) {
  observed <- !is.na(x)
  # The Mkv conditional assumes that every character varies among its observed
  # tips; a character constant there (such as character 81, which prepare.R
  # drops) must be removed first (#74)
  varies <- apply(x, 2, function(col) length(unique(col[!is.na(col)])) > 1L)
  if (!all(varies)) {
    stop("characters constant among their observed tips: ",
         paste(utils::head(which(!varies), 10), collapse = ", "))
  }
  key <- paste(nState, apply(observed, 2, function(o) paste(which(o), collapse = ",")))
  first <- !duplicated(key)
  pat <- list(k = nState[first], observed = observed[, first, drop = FALSE],
              count = tabulate(match(key, key[first]), sum(first)))
  # A pattern with fewer than two observed tips is constant whatever the
  # states, so its correction would be log(0)
  stopifnot(all(colSums(pat$observed) >= 2), sum(pat$count) == ncol(x))
  # Constant columns per K (observed tips in state 0, the rest unknown)
  pat$const <- lapply(split(seq_along(pat$k), pat$k), function(i) {
    ifelse(pat$observed[, i, drop = FALSE], 0L, NA_integer_)
  })
  pat
}

# log P(every observed tip in state 0) under Mk with K states and a uniform
# root, for each pattern of `pat` (MkvPatterns()): pruning of one constant
# column per pattern, with the tips not observed in it as unknown.  Under
# symmetric Mk every partial likelihood of such a column has the form
# (L0, L1, ..., L1), so two numbers per node and pattern suffice, and all the
# patterns of all partitions are pruned together.  Same recursion and
# per-node rescaling as the R engine of MkLikelihood(); check-mkv.R checks it
# against MkLikelihood() column by column.
# ConstantPatternLogLik() by the C++ engine, whose pruner caches partial
# likelihoods between calls (#110), one constant matrix per K.  Builds without
# .MkSiteLogLik() (before #110) use the R route.
PatternLogLik <- function(tree, pat, lengths, engine) {
  if (TempoEngine(engine) != "cpp" || !exists(".MkSiteLogLik", .ns)) {
    return(ConstantPatternLogLik(tree, pat, lengths))
  }
  out <- numeric(length(pat$k))
  for (k in unique(pat$k)) {
    i <- which(pat$k == k)
    out[i] <- get(".MkSiteLogLik", .ns)(tree, pat$const[[as.character(k)]], lengths, k)
  }
  out
}

ConstantPatternLogLik <- function(tree, pat, lengths) {
  nTip <- tree[["nTip"]]
  k <- pat$k
  kU <- unique(k)
  ki <- match(k, kU)
  # One column per node (contiguous), one row per pattern
  L0 <- matrix(1, length(k), nTip + tree[["nNode"]])
  L1 <- L0
  L1[, seq_len(nTip)] <- t(1 - pat$observed)
  kids <- tree[["kids"]]
  logScale <- 0
  for (v in tree[["postorder"]]) {
    a0 <- 1
    a1 <- 1
    for (kid in kids[v - nTip, ]) {
      # Per distinct K: P(stay), and (K - 1) P(move) = 1 - P(stay)
      stay <- 1 / kU + (kU - 1) / kU * exp(-kU * lengths[[kid]] / (kU - 1))
      off <- 1 - stay
      same <- stay + (kU - 2) / (kU - 1) * off
      l0 <- L0[, kid]
      l1 <- L1[, kid]
      a0 <- a0 * (stay[ki] * l0 + off[ki] * l1)
      a1 <- a1 * ((off / (kU - 1))[ki] * l0 + same[ki] * l1)
    }
    scale <- pmax(a0, a1)
    L0[, v] <- a0 / scale
    L1[, v] <- a1 / scale
    logScale <- logScale + log(scale)
  }
  root <- tree[["root"]]
  log((L0[, root] + (k - 1) * L1[, root]) / k) + logScale
}

# Move counts of a resumed segment, on the move names of the running
# TempoMCMC().  The schedule of this run (`current`) applies, so that a move
# switched on or rescaled since the checkpoint takes effect (#144), except that
# a move dropped at burn-in stays dropped: `tree` or `joint` (the only moves
# .DropMoves() zeroes) with a saved count of 0 whose request was positive.  A
# checkpoint written before the request was saved (`requested` NULL) cannot
# tell "dropped" from "not requested", and a saved 0 of `tree` or `joint`
# then stays 0 (#145 review, F3).
AlignMoves <- function(saved, current, requested = NULL) {
  unknown <- setdiff(names(saved), names(current))
  if (length(unknown)) {
    stop("checkpoint has moves this EvoTempo does not know: ", toString(unknown))
  }
  droppable <- intersect(c("tree", "joint"), names(saved))
  wasOn <- if (is.null(requested)) {
    rep(TRUE, length(droppable))
  } else {
    droppable %in% names(requested)[requested > 0]
  }
  replace(current, droppable[saved[droppable] == 0 & wasOn], 0)
}

RecordingStats <- function(tree, lengths = NULL, inverse = NULL) {
  pf <- parent.frame()
  if (is.null(lengths)) {
    # First call of a segment: `moves` is the schedule this run asked for, on
    # TempoMCMC()'s move names; it goes into the checkpoint, so that a resume
    # can tell a move dropped at burn-in from one that was not scheduled
    .cet$requested <- get("moves", envir = pf)
    r <- .cet$resume
    if (!is.null(r)) {
      # First call of a resumed segment: continue the captured chain
      for (v in c("st", "step", "jointStep", "ageStep")) {
        assign(v, r[[v]], envir = pf)
      }
      # TempoMCMC() has expanded this run's schedule over its move names;
      # moves dropped at burn-in stay dropped (AlignMoves())
      assign("moves", AlignMoves(r[["moves"]], .cet$requested, r[["requested"]]),
             envir = pf)
      .cet$resumedMoves <- list(saved = r[["moves"]], now = get("moves", envir = pf))
      if (!is.null(r[["mc3"]])) {
        # Coupled chains (CET_NCHAIN > 1): the state at every slot and the
        # tuning of every level; acceptance and swap counters restart
        m <- get("mc3", envir = pf, inherits = FALSE)
        m[c("chain", "slot")] <- r[["mc3"]][c("chain", "slot")]
        keep <- c("step", "jointStep", "ageStep")
        for (level in seq_along(m[["tune"]])) {
          m[["tune"]][[level]][keep] <- r[["mc3"]][["tune"]][[level]][keep]
          m[["tune"]][[level]][["moves"]] <- AlignMoves(
            r[["mc3"]][["tune"]][[level]][["moves"]], .cet$requested, r[["requested"]]
          )
        }
        assign("mc3", m, envir = pf)
      }
      assign(".Random.seed", r[["seed"]], envir = globalenv())
      .cet$resume <- NULL
      .cet$injected <- TRUE
    }
  } else {
    st <- get("st", envir = pf, inherits = FALSE)
    model <- get("model", envir = pf, inherits = FALSE)
    charLL <- if (.cet$power == 1) {
      st[["charLL"]]
    } else {
      chars <- get("characters", envir = pf, inherits = FALSE)
      if (is.null(chars)) 0 else PartitionedMk(
        st[["tree"]], chars,
        get(".CharacterLengths", .ns)(st[["tree"]], st[["set"]][["grid"]][["x"]],
                                      st[["paths"]], st[["par"]][["rate"]],
                                      model[["gamma"]]), power = 1)
    }
    .cet$records[[length(.cet$records) + 1L]] <- list(
      newick = TempoNewick(st[["tree"]]), charLL = charLL,
      state = st[c("tree", "par", "paths", "bin")])
    .cet$captured <- list(st = st, step = get("step", pf), jointStep = get("jointStep", pf),
                          ageStep = get("ageStep", pf), moves = get("moves", pf),
                          requested = .cet$requested, mc3 = get("mc3", pf),
                          seed = get(".Random.seed", globalenv()))
  }
  .statsOriginal(tree, lengths, inverse)
}

utils::assignInNamespace("MkLikelihood", PartitionedMk, ns = "EvoTempo")
utils::assignInNamespace(".TreeStats", RecordingStats, ns = "EvoTempo")

# Newick of a TempoTree, with branch lengths from ages; sampled ancestors are
# zero-length tips; the stem is the root edge
TempoNewick <- function(tt, digits = 6) {
  nTip <- tt[["nTip"]]
  age <- tt[["age"]]
  lab <- tt[["tipLabel"]]
  Sub <- function(v) {
    len <- if (is.na(tt[["parent"]][v])) NA else age[tt[["parent"]][v]] - age[v]
    s <- if (v <= nTip) {
      lab[v]
    } else {
      k <- tt[["kids"]][v - nTip, ]
      paste0("(", Sub(k[1]), ",", Sub(k[2]), ")")
    }
    if (is.na(len)) s else paste0(s, ":", formatC(max(len, 0), digits = digits, format = "f"))
  }
  paste0(Sub(tt[["root"]]), ":", formatC(tt[["stem"]], digits = digits, format = "f"), ";")
}

# ---- Data ----------------------------------------------------------------------
cetDir <- "data-raw/empirical/penguins/cet"

# A child process (Rscript) with environment variables set for the call, for
# the pipeline's checks.  system2(env = ) does not reach the child on Windows:
# R puts the "NAME=value" strings on the command line, where Rscript takes the
# first as an argument and exits with status 5 (#158).  So the variables are set
# in this process for the call, and on exit each is restored to its earlier
# value, or unset again if it was unset.  `env`: a named vector or "NAME=value"
# strings (split at the first "="); `unset`: names the child must not see.
# Returns system2()'s output (stdout and stderr, with attribute "status").
System2Env <- function(command, args = character(), env = character(), unset = character()) {
  if (length(env) && is.null(names(env))) {
    env <- stats::setNames(sub("^[^=]*=", "", env), sub("=.*$", "", env))
  }
  keys <- union(names(env), unset)
  if (length(keys)) {
    old <- Sys.getenv(keys, unset = NA, names = TRUE)
    on.exit({
      was <- !is.na(old)
      if (any(was)) do.call(Sys.setenv, as.list(old[was]))
      if (any(!was)) Sys.unsetenv(names(old)[!was])
    }, add = TRUE)
  }
  if (length(env)) do.call(Sys.setenv, as.list(env))
  if (length(unset)) Sys.unsetenv(unset)
  suppressWarnings(system2(command, args, stdout = TRUE, stderr = TRUE))
}

LoadPenguins <- function(startTree = file.path(cetDir, "data", "start-tree.nwk")) {
  tips <- read.csv("data-raw/empirical/penguins/penguins_tips.csv")
  tr <- read.tree(startTree)
  nTip <- Ntip(tr)
  info <- tips[match(tr$tip.label, tips$taxon), ]
  stopifnot(!anyNA(info$taxon))
  depth <- node.depth.edgelength(tr)
  extant <- info$status == "extant"
  age <- max(depth[which(extant)]) - depth
  age[which(extant)] <- 0
  len <- numeric(nTip + tr$Nnode)
  len[tr$edge[, 2]] <- tr$edge.length
  tipType <- ifelse(extant, "extant", ifelse(len[seq_len(nTip)] < 1e-9, "ancestor", "fossil"))
  ranges <- cbind(info$min_age, info$max_age)
  ranges[extant, ] <- 0
  # Rounding in the Newick: keep fossil tips inside their ranges
  fos <- which(tipType == "fossil")
  age[fos] <- pmin(pmax(age[fos], ranges[fos, 1]), ranges[fos, 2])
  tt <- TempoTree(tr, ages = age, tipType = tipType, ranges = ranges)
  chars <- read.csv(file.path(cetDir, "data", "characters.csv"), check.names = FALSE)
  parts <- read.csv(file.path(cetDir, "data", "partitions.csv"))
  x <- as.matrix(chars[match(tr$tip.label, chars$taxon), -1])
  storage.mode(x) <- "integer"
  rownames(x) <- tr$tip.label
  attr(x, "parts") <- lapply(sort(unique(parts$nState)), function(k) {
    cols <- which(parts$nState == k)
    list(k = k, x = x[, cols, drop = FALSE], const = matrix(0L, nTip, 1))
  })
  attr(x, "mkv") <- MkvPatterns(x, parts$nState)
  list(tree = tt, characters = x, tips = info)
}

# ---- Model, priors, moves -------------------------------------------------------
cells <- data.frame(beta = c(0, 0, 1, 1), gamma = c(0, 1, 0, 1))
# A number as it appears in chain labels and cross.csv column names: plain
# decimal notation (never scientific, which ParseLabel() cannot read), with
# the fewest significant digits that read back as exactly `x` (#75)
FormatValue <- function(x) {
  stopifnot(length(x) == 1L, is.finite(x), x >= 0)
  for (d in 1:17) {
    s <- format(x, scientific = FALSE, digits = d, trim = TRUE)
    if (as.numeric(s) == x) return(s)
  }
  stop("cannot write ", x, " in plain decimal notation")
}
CellLabel <- function(beta, gamma) sprintf("b%sg%s", FormatValue(beta), FormatValue(gamma))

# Chain labels (run-chain.R): b<beta>g<gamma>[_mkv<variant>][_t<power>]_run<rep>.
# ParseLabel() stops on a label it cannot read (#75); before, it returned NULL,
# and Chains() dropped the directory without a message.
ParseLabel <- function(label) {
  m <- regmatches(label, regexec(
    "^b([0-9.]+)g([0-9.]+)(_mkv(allTips|none))?(_t([0-9.]+))?_run([0-9]+)$", label))[[1]]
  out <- if (length(m)) {
    data.frame(label = label, beta = as.numeric(m[2]), gamma = as.numeric(m[3]),
               mkv = if (nzchar(m[5])) m[5] else "pattern",
               power = if (nzchar(m[7])) as.numeric(m[7]) else 1, rep = as.integer(m[8]))
  }
  if (is.null(out) || anyNA(out[, c("beta", "gamma", "power", "rep")])) {
    stop(sprintf(paste("cannot parse chain label '%s': expected",
                       "b<beta>g<gamma>[_mkv<variant>][_t<power>]_run<rep>",
                       "with numbers in plain decimal notation"), label))
  }
  out
}
# Chain directories under `root`: every subdirectory holding run-chain.R
# output (seg*_samples.csv, checkpoint.rds or progress.txt) must have a
# readable label; other subdirectories (e.g. summary/) are ignored.  Only
# chains with at least one complete segment are returned.
Chains <- function(root) {
  dirs <- list.dirs(root, recursive = FALSE)
  isChain <- vapply(dirs, function(d) {
    length(Sys.glob(file.path(d, "seg*_samples.csv"))) > 0L ||
      file.exists(file.path(d, "checkpoint.rds")) || file.exists(file.path(d, "progress.txt"))
  }, TRUE)
  out <- do.call(rbind, lapply(dirs[isChain], function(d) {
    p <- ParseLabel(basename(d))
    if (!length(Sys.glob(file.path(d, "seg*_samples.csv")))) return(NULL)
    cbind(p, dir = d)
  }))
  if (is.null(out)) {
    out <- data.frame(label = character(), beta = numeric(), gamma = numeric(),
                      mkv = character(), power = numeric(), rep = integer(), dir = character())
  }
  out
}

# ---- Expected chain set (#101) ----------------------------------------------------
# `bayes-factors.R combine` must use every chain that was launched, not just the
# chains it happens to find with a cross.csv: eval writes cross.csv only after
# its checks pass, so a chain whose eval failed (or was never run) used to drop
# out of the Bayes factors without a message (found in the trilobite pipeline,
# #91 delta review, N2; this pipeline had the same gap).
#
# The expected set comes from the launch record <run root>/launch.csv, one row
# per launched group of chains (cells x replicates x rungs):
#   cell   the (beta, gamma) label as run-chain.R writes it: b0g0, b1g1, b0.5g0
#   reps   number of replicates; the group is runs 1..reps
#   power  character power (optional; default 1)
#   mkv    Mkv variant (optional; default "pattern")
# For example, the production launch (run-array.sh --array=1-16) plus one rung
# of 4 replicates (CET_CELL=b0.5g0, --array=1-4):
#   cell,reps
#   b0g0,4
#   b0g1,4
#   b1g0,4
#   b1g1,4
#   b0.5g0,4
# A rung launched with its own replicate count, a power ladder (power = t) or
# another Mkv variant (mkv = allTips or none) gets its own row.
# Without launch.csv the expected set is the production launch alone: the four
# cells x CET_BF_REPS (default 4) replicates at power 1.  `reps` must be a
# whole number >= 1 (2.7 used to be truncated to 2), and a record that selects
# no chain of the CET_MKV variant stops (#103 review, R103-8, R103-10).
ExpectedChains <- function(root, mkv = .cet$mkv) {
  f <- file.path(root, "launch.csv")
  if (file.exists(f)) {
    L <- utils::read.csv(f, colClasses = "character", strip.white = TRUE)
    if (!all(c("cell", "reps") %in% names(L)) || !nrow(L)) {
      stop(f, " needs columns cell and reps (optional: power, mkv) and at least one row")
    }
    source <- f
  } else {
    L <- data.frame(cell = mapply(CellLabel, cells$beta, cells$gamma),
                    reps = Sys.getenv("CET_BF_REPS", "4"))
    source <- sprintf("no launch.csv: production default, 4 cells x %s replicates", L$reps[1])
  }
  if (is.null(L$power)) L$power <- "1"
  if (is.null(L$mkv)) L$mkv <- "pattern"
  L$power[is.na(L$power) | !nzchar(L$power)] <- "1"
  L$mkv[is.na(L$mkv) | !nzchar(L$mkv)] <- "pattern"
  out <- do.call(rbind, lapply(seq_len(nrow(L)), function(i) {
    reps <- if (grepl("^[0-9]+$", trimws(L$reps[i]))) as.integer(L$reps[i]) else NA_integer_
    power <- suppressWarnings(as.numeric(L$power[i]))
    if (is.na(reps) || reps < 1L || is.na(power)) {
      stop(sprintf("%s row %d: reps must be a whole number >= 1 (got '%s') and power a number",
                   source, i, L$reps[i]))
    }
    cell <- ParseLabel(paste0(L$cell[i], "_run1"))
    label <- paste0(CellLabel(cell$beta, cell$gamma), MkvSuffix(L$mkv[i]),
                    if (power != 1) paste0("_t", FormatValue(power)), "_run", seq_len(reps))
    do.call(rbind, lapply(label, ParseLabel))
  }))
  out <- out[out$mkv == mkv, ]
  if (!nrow(out)) stop(sprintf("%s: no expected chain of Mkv variant %s (CET_MKV)", source, mkv))
  if (anyDuplicated(ChainKey(out))) stop(source, " lists a chain twice")
  attr(out, "source") <- source
  out
}
ChainKey <- function(x) {
  if (!nrow(x)) return(character())
  paste(vapply(x$beta, FormatValue, ""), vapply(x$gamma, FormatValue, ""), x$mkv,
        vapply(x$power, FormatValue, ""), x$rep)
}
# Every chain directory under `root` (run-chain.R output: seg*_samples.csv,
# checkpoint.rds or progress.txt), with or without a complete segment, so that a
# launched chain missing from the record is flagged even before it has written
# a segment (R103-9)
ChainDirs <- function(root) {
  dirs <- list.dirs(root, recursive = FALSE)
  isChain <- vapply(dirs, function(d) {
    length(Sys.glob(file.path(d, "seg*_samples.csv"))) > 0L ||
      file.exists(file.path(d, "checkpoint.rds")) || file.exists(file.path(d, "progress.txt"))
  }, TRUE)
  out <- do.call(rbind, lapply(dirs[isChain], function(d) cbind(ParseLabel(basename(d)), dir = d)))
  if (is.null(out)) {
    out <- data.frame(label = character(), beta = numeric(), gamma = numeric(),
                      mkv = character(), power = numeric(), rep = integer(), dir = character())
  }
  out
}
# Segment cap (#107 review, R107-9): so that a summary can be reproduced while
# its chains are extended, CET_MAX_SEG = m > 0 makes eval, combine and the
# fingerprint read only segments 1..m of each chain, and CET_MAX_SEG_RUNG
# (default CET_MAX_SEG) does the same for chains other than the four
# production cells at power 1 (ladder rungs, power ladders).  For example,
# the 400 000-iteration results of #107 read CET_MAX_SEG=40 CET_MAX_SEG_RUNG=20.
# 0 (default) reads every segment.
# The cap is parsed strictly (#105 delta review, C4): unset or empty means no
# cap; otherwise it must be a whole number >= 1 written as digits ("40", not
# "40.7", "-1", "0" or "4e1").  The value 0 means "no cap" in what eval
# records (evalMaxSeg).
ParseCap <- function(name) {
  v <- trimws(Sys.getenv(name))
  if (!nzchar(v)) return(NA_integer_)
  if (!grepl("^[0-9]+$", v) || as.numeric(v) < 1) {
    stop(sprintf("%s = '%s': a segment cap must be a whole number >= 1 (unset for no cap)", name, v))
  }
  as.integer(v)
}
SegCap <- function(label) {
  m <- ParseCap("CET_MAX_SEG")
  p <- tryCatch(ParseLabel(label), error = function(e) NULL)
  production <- !is.null(p) && p$power == 1 && p$beta %in% c(0, 1) && p$gamma %in% c(0, 1)
  if (!production) {
    r <- ParseCap("CET_MAX_SEG_RUNG")
    if (!is.na(r)) m <- r
  }
  if (is.na(m)) 0L else m
}
# Segment files of a chain: every file, or under a cap m exactly segments
# 1..m, which must all be present (#105 delta review, C2: a missing early
# segment must not shift the window).  With `strict = FALSE` a capped set
# that is not yet complete returns what is present of 1..m (ChainComplete()).
SegFiles <- function(dir, what = "samples.csv", strict = TRUE) {
  m <- SegCap(basename(dir))
  if (m == 0L) return(sort(Sys.glob(file.path(dir, paste0("seg*_", what)))))
  f <- file.path(dir, sprintf("seg%04d_%s", seq_len(m), what))
  have <- file.exists(f)
  if (strict && !all(have)) {
    stop(sprintf("%s: segment cap %d, but segment(s) %s of 1..%d are missing", basename(dir), m,
                 paste(which(!have), collapse = ", "), m))
  }
  f[have]
}
# A chain is complete when the last line of its progress.txt says so
# (run-chain.R writes "<time> complete" after the last segment, and a resumed
# or extended chain writes later lines after any earlier "complete")
ChainComplete <- function(dir) {
  # Under a segment cap m, complete means that run-chain.R's checkpoint, written
  # atomically after a segment's files, records segment m or later, and that
  # segments 1..m are all present (#105 delta review, C1/C2: counting files
  # would accept a segment still being written)
  m <- SegCap(basename(dir))
  if (m > 0L) {
    ckp <- file.path(dir, "checkpoint.rds")
    seg <- if (file.exists(ckp)) tryCatch(readRDS(ckp)$segment, error = function(e) NULL)
    return(isTRUE(seg >= m) && length(SegFiles(dir, strict = FALSE)) == m)
  }
  f <- file.path(dir, "progress.txt")
  if (!file.exists(f)) return(FALSE)
  x <- trimws(readLines(f, warn = FALSE))
  x <- x[nzchar(x)]
  length(x) > 0L && grepl(" complete$", x[length(x)])
}
# What eval read (R103-2): the number of sample rows and an md5 over the
# chain's seg*_samples.csv files (not the states files, which may be deleted
# once eval has run).  eval records both in cross.csv (evalSamples,
# evalSegMd5), and combine refuses a cross.csv whose chain has changed since.
SegmentFingerprint <- function(dir) {
  f <- SegFiles(dir)
  n <- sum(vapply(f, function(x) nrow(utils::read.csv(x)), 0L))
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeLines(paste(basename(f), unname(tools::md5sum(f))), tmp)
  # "md5:" keeps read.csv from reading an all-digit hash as a number
  list(samples = n, md5 = paste0("md5:", unname(tools::md5sum(tmp))))
}
# Problems with the cross.csv files combine is about to use (`cross`, named by
# chain label; `ch`, their rows of Chains()): stale (eval read other sample
# files than the chain has now, or recorded nothing; R103-2), and, when `tol`
# is given, eval's checks: `check` within the stricter of `tol` and the
# tolerance eval recorded (evalTol), `checkChar` within the stricter of
# `tolChar` and evalTolChar, all finite, both tolerances recorded as positive
# numbers (review of #91, A2; R103-2; #105 review, R105-3/5/7/8).  Returns one
# line per bad chain, starting with its label.
CrossProblems <- function(ch, cross, tol = NULL, tolChar = tol) {
  unlist(lapply(seq_along(cross), function(i) {
    x <- cross[[i]]
    lab <- names(cross)[i]
    if (!all(c("evalSamples", "evalSegMd5") %in% names(x))) {
      return(sprintf("%s: cross.csv does not record what eval read (written before #103); rerun eval", lab))
    }
    # The segment cap eval read under must be combine's (#105 delta review, C3)
    if (!"evalMaxSeg" %in% names(x)) {
      return(sprintf("%s: cross.csv does not record eval's segment cap (written before the #105 delta review); rerun eval", lab))
    }
    capNow <- SegCap(lab)
    if (!identical(suppressWarnings(as.integer(x$evalMaxSeg[1])), capNow)) {
      return(sprintf("%s: segment cap mismatch: eval read with cap %s, combine runs with cap %d (0 = none); set the same CET_MAX_SEG / CET_MAX_SEG_RUNG or rerun eval",
                     lab, format(x$evalMaxSeg[1]), capNow))
    }
    fp <- SegmentFingerprint(ch$dir[ch$label == lab])
    if (x$evalSamples[1] != fp$samples || x$evalSegMd5[1] != fp$md5) {
      return(sprintf("%s: cross.csv is stale: eval read %d samples (md5 %s), the chain now has %d (md5 %s); rerun eval",
                     lab, x$evalSamples[1], x$evalSegMd5[1], fp$samples, fp$md5))
    }
    if (is.null(tol)) return(NULL)
    if (!all(c("check", "checkChar") %in% names(x))) {
      return(sprintf("%s: cross.csv has no check or checkChar column (written before #104); rerun eval", lab))
    }
    # The tolerances eval applied are required, and must be positive numbers
    # (a character or NA value would make the comparison meaningless; R105-7/8)
    if (!all(c("evalTol", "evalTolChar") %in% names(x))) {
      return(sprintf("%s: cross.csv records no evalTol or evalTolChar (written before the #105 review); rerun eval", lab))
    }
    et <- suppressWarnings(as.numeric(x$evalTol[1]))
    etc <- suppressWarnings(as.numeric(x$evalTolChar[1]))
    if (!isTRUE(et > 0) || !isTRUE(etc > 0)) {
      return(sprintf("%s: cross.csv records evalTol %s and evalTolChar %s; both must be positive numbers; rerun eval",
                     lab, format(x$evalTol[1]), format(x$evalTolChar[1])))
    }
    chk <- suppressWarnings(as.numeric(x$check))
    chc <- suppressWarnings(as.numeric(x$checkChar))
    bad <- sum(!is.finite(chk)) + sum(!is.finite(chc))
    if (bad) {
      return(sprintf("%s: cross.csv fails eval's checks: %d non-finite check or checkChar value(s)", lab, bad))
    }
    use <- min(tol, et)
    useChar <- min(tolChar, etc)
    if (max(abs(chk)) > use || max(abs(chc)) > useChar) {
      return(sprintf("%s: cross.csv fails eval's checks (max |check| %.3g, tolerance %g; max |checkChar| %.3g, tolerance %g)",
                     lab, max(abs(chk)), use, max(abs(chc)), useChar))
    }
    NULL
  }))
}
# Compare the chains under `root` (`found`: Chains(), chains with a complete
# segment) with the expected set.  For the CET_MKV variant, combine stops if:
# - an expected chain has no complete segment;
# - an expected chain at power 1 (the chains the bridges use) has no cross.csv;
# - an expected chain is not complete (last progress.txt line; R103-2);
# - a chain directory, with or without a segment, is not in the record (R103-9);
# - two directories hold the same chain (e.g. b0g0_run1 and b0g0_run01; R103-7).
# The opt-outs are explicit and per chain: CET_BF_ALLOW_MISSING (labels such as
# b0g0_run3) lets combine leave a missing chain out, everywhere: bridges and
# stepping-stone; CET_BF_ALLOW_INCOMPLETE lets it use a chain that is not
# complete.  Each named chain must be expected.  Returns the labels left out,
# with attribute "incomplete" (the incomplete chains used on request).
# With `ladderSoft`, an absent or incomplete chain at a power other than 1 does
# not stop the check: the bridges do not use it, so its cell's ladder is left
# for the caller to skip.  Those labels are the attribute "ladderBlocked" (#96).
CheckChainSet <- function(root, found, mkv = .cet$mkv,
                          allow = strsplit(Sys.getenv("CET_BF_ALLOW_MISSING"), ",")[[1]],
                          allowIncomplete = strsplit(Sys.getenv("CET_BF_ALLOW_INCOMPLETE"), ",")[[1]],
                          ladderSoft = FALSE) {
  allow <- trimws(allow[nzchar(trimws(allow))])
  allowIncomplete <- trimws(allowIncomplete[nzchar(trimws(allowIncomplete))])
  expected <- ExpectedChains(root, mkv)
  found <- found[found$mkv == mkv, ]
  dirs <- ChainDirs(root)
  dirs <- dirs[dirs$mkv == mkv, ]
  dKey <- ChainKey(dirs)
  fKey <- ChainKey(found)
  eKey <- ChainKey(expected)
  hasCross <- file.exists(file.path(found$dir, "cross.csv"))
  absent <- expected$label[!eKey %in% fKey]
  noCross <- found$label[fKey %in% eKey & found$power == 1 & !hasCross]
  unknown <- dirs$label[!dKey %in% eKey]
  unknown <- paste0(unknown, ifelse(dirs$label[!dKey %in% eKey] %in% found$label, "",
                                    " (no complete segment yet)"))
  dup <- dirs$label[dKey %in% dKey[duplicated(dKey)]]
  missing <- c(absent, noCross)
  leftOut <- intersect(missing, allow)
  # Completeness matters for every chain that will be used (not for one left out)
  incomplete <- setdiff(found$label[fKey %in% eKey & !vapply(found$dir, ChainComplete, TRUE)], leftOut)
  badAllow <- setdiff(c(allow, allowIncomplete), expected$label)
  ladderBlocked <- character()
  if (ladderSoft) {
    isLadder <- function(labels) expected$power[match(labels, expected$label)] != 1
    ladderBlocked <- c(setdiff(absent[isLadder(absent)], allow),
                       setdiff(incomplete[isLadder(incomplete)], allowIncomplete))
    absent <- absent[!absent %in% ladderBlocked]
    incomplete <- setdiff(incomplete, ladderBlocked)
  }
  cat(sprintf(paste("Expected chains (mkv %s): %d (%s); found %d; missing %d; not complete %d;",
                    "not in the launch record %d\n"),
              mkv, nrow(expected), attr(expected, "source"), nrow(found), length(missing),
              length(incomplete), length(unknown)))
  List <- function(what, x) if (length(x)) paste0(what, ": ", paste(x, collapse = ", "))
  problems <- c(
    List("no complete segment (chain directory missing or empty)", setdiff(absent, allow)),
    List("no cross.csv (eval failed or was not run)", setdiff(noCross, allow)),
    List("not complete (last line of progress.txt is not 'complete'; CET_BF_ALLOW_INCOMPLETE to use anyway)",
         setdiff(incomplete, allowIncomplete)),
    List("found but not in the launch record (add to <run root>/launch.csv)", unknown),
    List("two directories hold the same chain", dup),
    List("CET_BF_ALLOW_MISSING / CET_BF_ALLOW_INCOMPLETE name chains that are not expected", badAllow))
  if (length(problems)) {
    stop("combine: the chain set does not match the launch record; no Bayes factor is reported.\n  ",
         paste(problems, collapse = "\n  "),
         "\n  To leave a chain out on purpose, name it in CET_BF_ALLOW_MISSING.", call. = FALSE)
  }
  if (length(leftOut)) {
    cat(sprintf("Left out on request (CET_BF_ALLOW_MISSING): %s (from bridges and stepping-stone)\n",
                paste(leftOut, collapse = ", ")))
  }
  usedIncomplete <- intersect(incomplete, allowIncomplete)
  if (length(usedIncomplete)) {
    cat(sprintf("Used although not complete (CET_BF_ALLOW_INCOMPLETE): %s\n",
                paste(usedIncomplete, collapse = ", ")))
  }
  structure(leftOut, incomplete = usedIncomplete, ladderBlocked = ladderBlocked)
}
# chains-used.csv (R103-12): every chain of the CET_MKV variant combine found
# or expected, with its role in the outputs beside it
ChainsUsed <- function(chAll, leftOut, cross, mkv = .cet$mkv) {
  x <- chAll[chAll$mkv == mkv, c("label", "beta", "gamma", "mkv", "power", "rep")]
  if (length(leftOut)) {
    x <- rbind(x, do.call(rbind, lapply(leftOut, ParseLabel))[, names(x)])
    x <- x[!duplicated(x$label), ]
  }
  x$role <- ifelse(x$label %in% leftOut, "left out (CET_BF_ALLOW_MISSING)",
                   ifelse(x$power == 1, "bridge", "stepping-stone"))
  x$incompleteAllowed <- x$label %in% attr(leftOut, "incomplete")
  x$evalSamples <- vapply(x$label, function(l) if (is.null(cross[[l]])) NA_real_ else
    as.numeric(cross[[l]]$evalSamples[1]), 0)
  x$evalSegMd5 <- vapply(x$label, function(l) if (is.null(cross[[l]]$evalSegMd5)) NA_character_ else
    as.character(cross[[l]]$evalSegMd5[1]), "")
  # Segment cap of this combine (0 = none; #105 delta review, C3)
  x$segmentCap <- vapply(x$label, SegCap, 0L)
  x
}

# The tempo grid of the target.  run-chain.R reads it from the environment;
# eval sets .cet$nBin and .cet$zMax from the chain's checkpoint (EvalGrid()),
# so that it scores states on the grid they were drawn on (#76, #140)
CetModel <- function(beta, gamma,
                     nBin = if (is.null(.cet$nBin)) as.integer(Sys.getenv("CET_NBIN", "26")) else .cet$nBin,
                     zMax = if (is.null(.cet$zMax)) as.numeric(Sys.getenv("CET_ZMAX", "5")) else .cet$zMax) {
  DCETModel(nBin = nBin, zRange = c(-zMax, zMax), beta = beta, gamma = gamma,
            rho = 1, condition = "extant", start = "origin")
}

# Log-normal priors truncated at +-4 sdlog (as rung 7; keeps the stiff E solver
# away from extreme rates), renormalised
LnTrunc <- function(meanlog, sdlog, zTrunc = 4) {
  logMass <- log(2 * stats::pnorm(zTrunc) - 1)
  force(meanlog)
  force(sdlog)
  function(x) {
    if (!(x > 0) || abs(log(x) - meanlog) > zTrunc * sdlog) return(-Inf)
    stats::dlnorm(x, meanlog, sdlog, log = TRUE) - logMass
  }
}
# Rates per Myr.  lambda, mu, psi: broad, the same in the RevBayes comparator
# (revbayes/penguins_morph_fbd.Rev).  theta: reversion time 1/theta with median
# 20 Myr, 95% 2.8-140 Myr.  s: the UCLN log-sd prior of the source analysis
# and the RevBayes baselines (Gamma, shape 0.5396, scale 0.3819).  rate: the
# morphological clock prior of the source analysis, LogNormal(-5.5, 2).
CetPriors <- function() {
  list(lambda = LnTrunc(log(0.1), 1.5), mu = LnTrunc(log(0.1), 1.5),
       psi = LnTrunc(log(0.05), 1.5), theta = LnTrunc(log(0.05), 1),
       s = GammaTrunc(0.5396, 0.3819, 3), rate = LnTrunc(-5.5, 2))
}
# Gamma prior truncated to (0, hi], renormalised.  The bound matters for s: in
# the (0, 0) cell, where s enters only the path density, the burn-in step size
# for s grew to 12.8 and a proposal of s = 86.8 reached the generator, whose
# self-rate theta e^x (alpha = 1) overflows at x = 5 s = 434, and the eigen()
# failure in TempoEquilibrium() escapes TempoMCMC() as an error (12-minute
# pilot, 2026-10-31).  Above 3 lies 8.7e-5 of the untruncated prior mass.
GammaTrunc <- function(shape, scale, hi) {
  logMass <- stats::pgamma(hi, shape, scale = scale, log.p = TRUE)
  function(x) {
    if (!(x > 0 && x <= hi)) return(-Inf)
    stats::dgamma(x, shape, scale = scale, log = TRUE) - logMass
  }
}
# Origin ~ U(0, 160) Ma, as the source analysis and the RevBayes baselines
CetAgePriors <- function() {
  list(origin = function(a) if (a > 0 && a < 160) -log(160) else -Inf)
}
# Starting parameters: the round-1 total-evidence posterior means (lambda
# 0.20, mu 0.16; psi from the sampling proportion; clock_morph 0.017), each
# multiplied by exp(N(0, 1)) for every chain, replicate 1 included (#89 review,
# R89-5: dispersed starts; before, exp(N(0, 0.2^2)) and none for replicate 1).
# The draw uses its own stream, set.seed(9000 + index), and leaves the chain's
# random-number state untouched.  A draw is rejected, and the next one from the
# same stream taken, while its log posterior is not finite: the log prior, the
# origin age prior, the log augmented density of a tempo-path draw from the
# start state (as TempoMCMC() builds it: .Precompute(), .AddSlices(),
# .Messages(), .SampleTree()) and the character log-likelihood.  Without
# `tree`, no check is made (as before).  Returns the parameters, with
# attributes "attempts" and "logPost".
CetStartLogPost <- function(par, tree, model, characters, priors, nSlice = 20) {
  tryCatch({
    lp <- sum(vapply(names(priors), function(p) priors[[p]](par[[p]]), 0))
    if (!is.finite(lp)) return(-Inf)
    tt <- get(".NoRootAncestor", .ns)(get(".ForModel", .ns)(TempoTree(tree), model))
    la <- CetAgePriors()$origin(get(".StartAge", .ns)(tt))
    set <- get(".AddSlices", .ns)(tt, get(".Precompute", .ns)(tt, par, model), nSlice)
    msg <- get(".Messages", .ns)(tt, set)
    draw <- get(".SampleTree", .ns)(tt, set, msg)
    aug <- get(".LogAugmented", .ns)(tt, set, draw[["paths"]], draw[["bin"]])
    chr <- get("MkLikelihood", .ns)(tt, characters,
                                    get(".CharacterLengths", .ns)(tt, set[["grid"]][["x"]],
                                                                 draw[["paths"]], par[["rate"]],
                                                                 model[["gamma"]]), 2L)
    lp + la + aug + chr
  }, error = function(e) structure(-Inf, error = conditionMessage(e)))
}
CetStart <- function(index, tree = NULL, model = NULL, characters = NULL, priors = CetPriors(),
                     nSlice = 20, sdlog = 1, maxAttempts = 100L) {
  centre <- list(lambda = 0.2, mu = 0.15, psi = 0.05, theta = 0.05, s = 0.2, rate = 0.017)
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()))
  set.seed(9000 + index)
  lastError <- NULL
  for (attempt in seq_len(maxAttempts)) {
    start <- lapply(centre, function(v) v * exp(stats::rnorm(1, 0, sdlog)))
    lp <- if (is.null(tree)) NA_real_ else CetStartLogPost(start, tree, model, characters,
                                                           priors, nSlice)
    if (is.null(tree) || is.finite(lp)) {
      return(structure(start, attempts = attempt, logPost = as.numeric(lp)))
    }
    lastError <- attr(lp, "error")
  }
  stop("CetStart(): no start with a finite log posterior in ", maxAttempts, " draws",
       if (!is.null(lastError)) paste0("; last error: ", lastError))
}
# Default schedule (TempoMoves(): local path moves for 0.25 of the tree and a
# shift with gamma != 0; whole-tree draws and joint sweeps with gamma = 0)
# plus tree moves in proportion to the tree, scaled by CET_TREE_MOVES
CetMoves <- function(tt, characters, model,
                     scale = as.numeric(Sys.getenv("CET_TREE_MOVES", "1")),
                     fnpr = as.numeric(Sys.getenv("CET_FNPR", "0"))) {
  nBif <- sum(!tt$sampled)
  nFossil <- sum(tt$tipType != "extant")
  c(TempoMoves(tt, characters, model),
    nodeAge = ceiling(scale * 0.25 * nBif), fossilAge = ceiling(scale * 0.25 * nFossil),
    slide = ceiling(scale * 0.15 * nBif), saJump = ceiling(scale * 0.1 * nFossil),
    originAge = 1,
    # fnpr (#110): only when CET_FNPR > 0, 0.15 of the bifurcations per unit
    if (fnpr > 0) c(fnpr = ceiling(fnpr * 0.15 * nBif)))
}

# Default RNG seed of a chain (run-chain.R; CET_SEED overrides).  The four
# production cells at power 1 and the default Mkv variant keep 1000 * cell + rep,
# so that their chains stay reproducible.  Every other chain, which used to
# share a seed with other chains of the same replicate (every stone of a power
# ladder, every rung), gets a seed derived from its full label (cell, Mkv
# variant, power, replicate), at least 1e6 so that it cannot meet a production
# seed (#93).
DefaultSeed <- function(cell, rep, label, production) {
  if (production) return(1000 * cell + rep)
  h <- 0
  for (code in utf8ToInt(label)) h <- (h * 31 + code) %% 2000000011
  1e6 + h
}

# Number of tempo bins and half-range of the grid that a checkpoint's chain ran
# on: the fields run-chain.R records, and for an older checkpoint the number of
# bins of the stored state's grid (its zMax is then unknown, NA).  NA, NA for a
# checkpoint with neither.
CheckpointGrid <- function(ckp) {
  nBin <- ckp[["nBin"]]
  if (is.null(nBin)) nBin <- length(ckp[["captured"]][["st"]][["set"]][["grid"]][["x"]])
  if (!length(nBin) || nBin == 0L) nBin <- NA_integer_
  list(nBin = as.integer(nBin), zMax = if (is.null(ckp[["zMax"]])) NA_real_ else ckp[["zMax"]],
       recorded = !is.null(ckp[["nBin"]]))
}
# Grids of the chains in `ch` (rows of Chains()), for combine (#76, review F1):
# what eval recorded in the chain's cross.csv (evalNBin, evalZMax), or, for a
# cross.csv written before that record, what the chain's checkpoint gives
# (CheckpointGrid(); zMax is NA when the checkpoint predates its record).  One
# grid is required across the chains: the bridge compares log densities, which
# are not comparable between tempo grids.  Returns problem lines (naming the
# chains) and `notes` on grids taken from checkpoints.
GridProblems <- function(ch, cross) {
  grid <- lapply(seq_along(cross), function(i) {
    x <- cross[[i]]
    if (all(c("evalNBin", "evalZMax") %in% names(x))) {
      return(list(nBin = as.integer(x$evalNBin[1]), zMax = as.numeric(x$evalZMax[1]), from = "cross.csv"))
    }
    f <- file.path(ch$dir[ch$label == names(cross)[i]], "checkpoint.rds")
    g <- if (file.exists(f)) CheckpointGrid(readRDS(f)) else list(nBin = NA_integer_, zMax = NA_real_)
    c(g[c("nBin", "zMax")], from = "checkpoint")
  })
  names(grid) <- names(cross)
  nBin <- vapply(grid, function(g) g$nBin, 0L)
  zMax <- vapply(grid, function(g) g$zMax, 0)
  problems <- character()
  if (anyNA(nBin)) {
    problems <- c(problems, sprintf("no tempo grid can be established for %s (cross.csv records none and the checkpoint is missing or holds no state)",
                                    paste(names(grid)[is.na(nBin)], collapse = ", ")))
  }
  ByValue <- function(v) paste(vapply(split(names(v), v), paste, "", collapse = ", "),
                               "at", names(split(names(v), v)), collapse = "; ")
  if (length(unique(nBin[!is.na(nBin)])) > 1L) {
    problems <- c(problems, paste("the chains do not share one tempo grid: bins",
                                  ByValue(stats::setNames(nBin, names(grid))[!is.na(nBin)])))
  }
  if (length(unique(zMax[!is.na(zMax)])) > 1L) {
    problems <- c(problems, paste("the chains do not share one tempo grid: zMax",
                                  ByValue(stats::setNames(zMax, names(grid))[!is.na(zMax)])))
  }
  fromCkp <- names(grid)[vapply(grid, function(g) g$from == "checkpoint", TRUE)]
  list(problems = problems,
       notes = if (length(fromCkp)) sprintf("grid taken from the checkpoint (cross.csv predates its record): %s",
                                            paste(fromCkp, collapse = ", ")))
}
# Grid for eval: the chain's own.  CET_NBIN / CET_ZMAX, if set, must agree with
# the checkpoint (a conflict stops); the number of bins is required, and the
# half-range is the environment's (default 5) when the checkpoint predates
# its record (`unverified` says so; #76, #140).
EvalGrid <- function(ckp, ckpFile) {
  g <- CheckpointGrid(ckp)
  if (is.na(g$nBin)) {
    stop(sprintf("%s records no tempo grid and holds no state to read it from", ckpFile),
         call. = FALSE)
  }
  envBins <- Sys.getenv("CET_NBIN")
  if (nzchar(envBins) && as.integer(envBins) != g$nBin) {
    stop(sprintf("CET_NBIN is %s, but %s has %d bins", envBins, ckpFile, g$nBin), call. = FALSE)
  }
  envZ <- Sys.getenv("CET_ZMAX")
  if (!is.na(g$zMax) && nzchar(envZ) && as.numeric(envZ) != g$zMax) {
    stop(sprintf("CET_ZMAX is %s, but %s has z +-%g", envZ, ckpFile, g$zMax), call. = FALSE)
  }
  list(nBin = g$nBin, zMax = if (is.na(g$zMax)) as.numeric(Sys.getenv("CET_ZMAX", "5")) else g$zMax,
       unverified = c(if (is.na(g$zMax)) "zMax", if (!g$recorded) "nBin"))
}
# Settings of this run against those a checkpoint recorded (run-chain.R).
# Returns the fields that differ and those that the checkpoint does not record
# and that cannot be recovered from it.  For a checkpoint without nBin the
# number of bins comes from its stored state.
TargetDiff <- function(ckp, now) {
  g <- CheckpointGrid(ckp)
  was <- list(nBin = g$nBin, zMax = g$zMax, thin = ckp[["thin"]], seg = ckp[["seg"]])
  differs <- character()
  unchecked <- character()
  for (n in names(now)) {
    w <- was[[n]]
    if (is.null(w) || is.na(w)) {
      unchecked <- c(unchecked, n)
    } else if (!isTRUE(all.equal(as.numeric(w), as.numeric(now[[n]])))) {
      differs <- c(differs, sprintf("%s: checkpoint %s, this run %s", n, format(w), format(now[[n]])))
    }
  }
  list(differs = differs, unchecked = unchecked)
}

# ---- Sampled ancestor at the root (#112, #170, #175) -------------------------------
# Builds of EvoTempo before #170 refuse a sampled ancestor at the root, so their
# chains sampled a restricted model: the FBD prior conditioned on A = {no root
# sampled ancestor}.  Builds from #170 on sample the full model, as RevBayes
# does.  The package version does not mark the change, so it is probed: the
# samplers' own checks, .ForModel() and .NoRootAncestor(), on a one-fossil tree below
# an origin.
RootSAAllowed <- function() {
  ns <- asNamespace("EvoTempo")
  for (f in c(".ForModel", ".NoRootAncestor")) {
    if (!exists(f, ns, inherits = FALSE)) {
      stop("RootSAAllowed(): EvoTempo has no ", f, "; update the probe", call. = FALSE)
    }
  }
  phy <- structure(list(edge = rbind(c(3L, 1L), c(3L, 2L)), edge.length = c(0, 1),
                        tip.label = c("f", "a"), Nnode = 1L, root.edge = 1), class = "phylo")
  tt <- EvoTempo::TempoTree(phy)
  if (!isTRUE(tt$sampled[tt$root - tt$nTip])) {
    stop("RootSAAllowed(): the probe tree has no sampled ancestor at the root", call. = FALSE)
  }
  # Before #170 both checks stopped on such a tree
  tryCatch({
    get(".NoRootAncestor", ns)(get(".ForModel", ns)(tt, EvoTempo::DCETModel(nBin = 3, start = "origin")))
    TRUE
  }, error = function(e) FALSE)
}

# ChainRootSA() and CetRestricted(), which read what run-chain.R records, are
# in ml-helpers.R (used by ml-summary.R and stage1-results.R).

# The installed EvoTempo build: version, commit (BUILD_SHA, written by the
# Hamilton build scripts, if present) and md5 of the compiled code and R
# database (as the trilobite pipeline's BuildId())
PenguinBuild <- function(pkg = "EvoTempo") {
  dir <- find.package(pkg)
  shaFile <- file.path(dir, "BUILD_SHA")
  files <- sort(c(Sys.glob(file.path(dir, "libs", "*.so")), Sys.glob(file.path(dir, "libs", "*.dll")),
                  Sys.glob(file.path(dir, "libs", "*", "*.so")), Sys.glob(file.path(dir, "libs", "*", "*.dll")),
                  file.path(dir, "R", paste0(pkg, ".rdb"))))
  files <- files[file.exists(files)]
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeLines(paste(basename(files), unname(tools::md5sum(files))), tmp)
  list(version = as.character(utils::packageVersion(pkg)),
       sha = if (file.exists(shaFile)) trimws(readLines(shaFile, n = 1L, warn = FALSE)) else "unrecorded",
       md5 = unname(tools::md5sum(tmp)))
}

# ---- Utilities -------------------------------------------------------------------
LogSumExp <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}
LogMeanExp <- function(x) LogSumExp(x) - log(length(x))
# Geyer initial monotone sequence ESS (as rungs 6-7)
Ess <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 4 || stats::var(x) == 0) return(NA_real_)
  ac <- stats::acf(x, lag.max = n - 1, plot = FALSE, demean = TRUE)$acf[, 1, 1]
  nPair <- length(ac) %/% 2
  pairSum <- ac[2 * seq_len(nPair) - 1] + ac[2 * seq_len(nPair)]
  stop1 <- which(pairSum <= 0)[1]
  if (!is.na(stop1)) pairSum <- pairSum[seq_len(stop1 - 1)]
  tau <- if (length(pairSum)) -1 + 2 * sum(cummin(pairSum)) else 1
  min(n, n / max(tau, 1e-8))
}
# Gelman-Rubin potential scale reduction over a list of chains
Psrf <- function(chains) {
  chains <- lapply(chains, function(x) x[is.finite(x)])
  n <- min(lengths(chains))
  if (length(chains) < 2 || n < 4) return(NA_real_)
  m <- vapply(chains, function(x) mean(utils::tail(x, n)), 0)
  w <- mean(vapply(chains, function(x) stats::var(utils::tail(x, n)), 0))
  b <- n * stats::var(m)
  if (w == 0) return(NA_real_)
  sqrt(((n - 1) / n * w + b / n) / w)
}
