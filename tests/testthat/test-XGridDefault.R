# The default grid (grid = "z") is unchanged by #146: seeded chains with `s`
# free reproduce the values computed on main before the change (fefe089).

xgdPhylo <- structure(
  list(edge = rbind(c(6, 7), c(7, 1), c(7, 8), c(8, 2), c(8, 3), c(6, 9),
                    c(9, 4), c(9, 5)),
       edge.length = c(1, 2, 1.5, 1.5, 0, 0.7, 1.2, 3.3),
       tip.label = c("a", "b", "f", "c", "d"), Nnode = 4, root.edge = 0.6),
  class = "phylo")
xgdTree <- TempoTree(xgdPhylo, ranges = cbind(c(0.2, 0, 0.5, 0.5, 0),
                                              c(2.5, 0, 3, 3.5, 0)))
xgdPar <- list(lambda = 0.5, mu = 0.2, psi = 0.1, theta = 0.3, s = 1, rate = 0.4)

XgdRun <- function(engine, model = DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7)) {
  set.seed(146)
  chars <- matrix(sample(0:1, 5 * 3, replace = TRUE), 5)
  priors <- c(TempoPriors()[c("lambda", "theta", "s")],
              rate = function(x) stats::dlnorm(x, log(0.3), 0.5, log = TRUE))
  run <- TempoMCMC(xgdTree, model, xgdPar, priors, nIter = 8, burnin = 0,
                   nSlice = 4, characters = chars,
                   moves = c(node = 1, tip = 1, branch = 1, joint = 1, shift = 1,
                             nodeAge = 1, slide = 1),
                   minAcceptance = 0, engine = engine)
  as.vector(as.matrix(run$samples[, c("lambda", "theta", "s", "rate", "logPost")]))
}

# Columns lambda, theta, s, rate, logPost of 8 samples, printed on
# ubuntu-latest (R release) by this test with main's code (PR #147, ae076cd)
xgdMainCpp <- c(
    0.41481070730288044, 0.36036536596328306, 0.36036536596328306, 0.4714119867784472,
    0.33867416206296841, 0.37105219342476303, 0.26966217925544594, 0.28529874484197992,
    0.27574401784399472, 0.38029426824308937, 0.26117248903002532, 0.24609295710522708,
    0.13485689839277296, 0.093751812286073891, 0.11594698876800627,
    0.098241385543375206, 0.89160984952861955, 0.82113050407710919, 1.2651949066205923,
    1.2240546834038806, 0.84994626667877804, 0.79745865299477448, 0.7863357765354313,
    0.70921170576136083, 0.34817725154044271, 0.34817725154044271, 0.34058099188667129,
    0.69303449869309075, 0.43446604784871956, 0.42292910028394742, 0.27301616549537977,
    0.38011156327219492, -38.107035665409313, -14.280632556991593, -24.904177269513735,
    -34.484463897138973, -42.259374977397876, -37.581862493842294, -45.427315346005038,
    -43.273821977673848)
xgdMainR <- c(
    0.41481070730288044, 0.36036536596328306, 0.36036536596328306, 0.4714119867784472,
    0.33867416206296841, 0.37105219342476303, 0.26966217925544594, 0.28529874484197992,
    0.27574401784399472, 0.38029426824308937, 0.26117248903002532, 0.24609295710522708,
    0.13485689839277296, 0.093751812286073891, 0.11594698876800627,
    0.098241385543375206, 0.89160984952861955, 0.82113050407710919, 1.2651949066205923,
    1.2240546834038806, 0.84994626667877804, 0.79745865299477448, 0.7863357765354313,
    0.70921170576136083, 0.34817725154044271, 0.34817725154044271, 0.34058099188667129,
    0.69303449869309075, 0.43446604784871956, 0.42292910028394742, 0.27301616549537977,
    0.38011156327219492, -38.107035665859151, -14.280632557579738, -24.904177270054596,
    -34.484463898175058, -42.259374977902361, -37.581862494796653, -45.42731534651805,
    -43.273821977968389)

test_that("Default-grid chains are those of main before #146", {
  # Bit for bit on the platform that printed them; round-off elsewhere
  tol <- if (identical(Sys.info()[["sysname"]], "Linux")) 1e-14 else 1e-8
  expect_equal(XgdRun("cpp"), xgdMainCpp, tolerance = tol)
  expect_equal(XgdRun("R"), xgdMainR, tolerance = tol)
  # The grid arguments at their defaults change nothing
  explicit <- DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7, grid = "z",
                        xRange = c(-1, 1), cover = 3)
  expect_identical(explicit, DCETModel(nBin = 11, zRange = c(-2, 2), rho = 0.7))
})
