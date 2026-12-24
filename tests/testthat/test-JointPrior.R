# `charPower` and `logPrior` (#48; dev/plans/char-power-joint-prior.md)
jpModel <- DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7)
jpPriors <- TempoPriors()[c("lambda", "mu", "theta", "s")]
jpPriors$rate <- function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE)
jpMoves <- c(tree = 1, node = 2, tip = 1, branch = 1, joint = 1, shift = 3,
             nodeAge = 1, fossilAge = 1, slide = 1)
JpRun <- function(priors = jpPriors, nIter = 20, ..., model = jpModel,
                  moves = jpMoves, seed = 7) {
  set.seed(seed)
  suppressWarnings(TempoMCMC(
    oracleTree, model, oraclePar, priors, nIter = nIter, burnin = 40, nSlice = 4,
    moves = moves, ...
  ))
}
SumPrior <- function(priors) {
  function(par) {
    sum(vapply(names(priors), function(p) priors[[p]](par[[p]]), 0))
  }
}
Shared <- function(run) run$samples[setdiff(names(run$samples), "charLL")]

test_that("`charPower` and `logPrior` are validated", {
  for (bad in list(-1, NA, Inf, c(1, 1), "1", NULL)) {
    expect_error(JpRun(charPower = bad), "single non-negative number")
  }
  Flat <- function(par) 0
  nm <- names(jpPriors)
  expect_error(JpRun(nm), "unless `logPrior`")
  expect_error(JpRun(nm, logPrior = 1), "must be a function")
  expect_error(JpRun(logPrior = Flat), "character vector")
  expect_error(JpRun(c("mu", "mu"), logPrior = Flat), "each once")
  expect_error(JpRun("nu", logPrior = Flat), "elements of `start`")
  for (bad in list(NaN, -Inf, NA_real_, c(0, 0), numeric(0), "0", NULL)) {
    expect_error(JpRun(nm, logPrior = function(par) bad), "single finite number")
  }
})

test_that("Power 0 samples as if there were no characters", {
  none <- JpRun()
  after <- stats::runif(1)
  zero <- JpRun(characters = oracleChars, charPower = 0)
  expect_identical(stats::runif(1), after)
  expect_identical(Shared(zero), none$samples)
  expect_identical(zero$acceptance, none$acceptance)
  expect_identical(zero$state$charLL, 0)
  # `charLL` is still the characters' log-likelihood
  st <- zero$state
  expect_equal(
    zero$samples$charLL[[20]],
    MkLikelihood(st$tree, oracleChars,
                 .CharacterLengths(st$tree, st$set$grid$x, st$paths, st$par$rate,
                                   jpModel$gamma))
  )
})

test_that("Power 0 ignores a likelihood of 0", {
  withr::local_envvar(EVOTEMPO_CACHE_CHECK = "1")
  start <- replace(oraclePar, "rate", 1e-300)
  Run <- function(...) {
    set.seed(2)
    TempoMCMC(oracleTree, jpModel, start, jpPriors["lambda"], nIter = 5,
              nSlice = 4, characters = oracleChars, ...)
  }
  expect_error(Run(), "at the start is not finite \\(-Inf\\)")
  zero <- Run(charPower = 0)
  expect_identical(zero$samples$charLL, rep(-Inf, 5))
  expect_true(all(is.finite(zero$samples$logPost)))
  expect_named(zero$moves, names(TempoMoves(oracleTree)))
})

test_that("Power 0 checks the characters before it samples", {
  nCall <- 0
  Count <- function(par) {
    nCall <<- nCall + 1
    0
  }
  expect_error(
    JpRun("lambda", logPrior = Count, characters = oracleChars[1:3, ], charPower = 0),
    "one row per tip"
  )
  expect_identical(nCall, 1)
})

test_that("A power equals a likelihood that is itself powered", {
  withr::local_envvar(EVOTEMPO_CACHE_CHECK = "1")
  moves <- replace(jpMoves, c("tree", "joint"), 0)
  Mk <- MkLikelihood
  for (nChain in 1:2) {
    Run <- function(...) {
      JpRun(characters = oracleChars, moves = moves, nChain = nChain,
            deltaHeat = 0.5, ...)
    }
    power <- Run(charPower = 0.4)
    ref <- with_mocked_bindings(Run(), MkLikelihood = function(...) 0.4 * Mk(...))
    expect_equal(Shared(power), Shared(ref))
    expect_equal(0.4 * power$samples$charLL, ref$samples$charLL)
    expect_equal(power$state$charLL, ref$state$charLL)
    expect_equal(power$swaps, ref$swaps)
    expect_false(isTRUE(all.equal(Shared(power), Shared(Run()))))
  }
})

test_that("A joint prior that is a product equals independent priors", {
  chars <- MkCharacters(oracleChars, nRateCat = 2)
  start <- c(oraclePar, alpha = 1)
  Run <- function(...) {
    set.seed(11)
    suppressWarnings(TempoMCMC(
      oracleTree, jpModel, start, ..., nIter = 30, burnin = 40, nSlice = 4,
      characters = chars, moves = jpMoves,
      charPriors = list(alpha = function(a) stats::dexp(a, log = TRUE))
    ))
  }
  seen <- NULL
  independent <- Run(jpPriors)
  joint <- Run(names(jpPriors), logPrior = function(par) {
    seen <<- union(seen, names(par))
    SumPrior(jpPriors)(par)
  })
  expect_equal(joint$samples, independent$samples)
  expect_identical(joint$acceptance, independent$acceptance)
  expect_gt(min(joint$acceptance[c("shift", "parameters")]), 0)
  expect_identical(seen, names(oraclePar))
  # Without characters the `joint` move accepts too
  independent <- JpRun()
  joint <- JpRun(names(jpPriors), logPrior = SumPrior(jpPriors))
  expect_equal(joint$samples, independent$samples)
  expect_gt(joint$acceptance[["joint"]], 0)

  set.seed(1)
  independent <- MarginalMCMC(oracleTree, jpModel, oraclePar, jpPriors[1:3],
                              nIter = 10, burnin = 20)
  set.seed(1)
  joint <- MarginalMCMC(oracleTree, jpModel, oraclePar, names(jpPriors)[1:3],
                        nIter = 10, burnin = 20, logPrior = SumPrior(jpPriors[1:3]))
  expect_equal(joint, independent)
})

test_that("The parameter sweep samples a prior under which parameters are dependent", {
  # log(p) bivariate normal, sd 0.5, correlation 0.8; the likelihood is flat
  rho <- 0.8
  LogPrior <- function(par) {
    z <- log(c(par$lambda, par$mu)) / 0.5
    -(z[[1]]^2 - 2 * rho * z[[1]] * z[[2]] + z[[2]]^2) / (2 * (1 - rho^2)) -
      log(par$lambda) - log(par$mu)
  }
  start <- list(lambda = 1, mu = 1)
  priors <- .JointPriors(names(start), LogPrior, start)
  set.seed(3)
  draws <- .RunParameterChain(start, priors, 20000, 200, 1,
                              function(...) list(value = 0))
  z <- log(as.matrix(draws[1:2])) / 0.5
  expect_lt(abs(PooledZ(list(z[, 1]), 0)), 4)
  expect_lt(abs(PooledZ(list(z[, 1]^2), 1)), 4)
  expect_lt(abs(PooledZ(list(z[, 1] * z[, 2]), rho)), 4)
})
