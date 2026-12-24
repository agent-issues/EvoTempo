# EvoTempo 0.0.0.9000

- `TempoMCMC()` takes about a tenth less time per iteration on the penguin and Hymenoptera data.  Seeded chains are unchanged ([#26](https://github.com/agent-issues/EvoTempo/issues/26)).
- `TempoMCMC()` returns a `checkpoint`, from which `TempoMCMC(resume = , nIter = )` continues the chain draw for draw as if it had not stopped, also in another session.  The other elements of the result are unchanged ([#48](https://github.com/agent-issues/EvoTempo/issues/48)).
- `TempoMCMC(record = )` calls a function on the state at each sample and returns its values in `records`, so that sampled trees and tempo paths can be kept or written to a file.  `TempoPhylo()` converts a sampled tree to class `phylo`.  Seeded chains are unchanged ([#48](https://github.com/agent-issues/EvoTempo/issues/48)).
- `TempoMCMC(charPower = )` raises the character likelihood to a power, for stepping-stone sampling; `charLL` in `samples` stays the log-likelihood itself.  Seeded chains are unchanged at the default, 1 ([#48](https://github.com/agent-issues/EvoTempo/issues/48)).
- `TempoMCMC(logPrior = )` and `MarginalMCMC(logPrior = )` take a joint log prior density of the parameters, with `priors` then a character vector naming the free ones, so that priors on net diversification, turnover and sampling proportion can be used.  Seeded chains without it are unchanged ([#48](https://github.com/agent-issues/EvoTempo/issues/48)).
- With `engine = "R"` and `location = "bm"`, `TempoMCMC()` and `MarginalMCMC()` reject a proposal of s so high (about 65 or more on a typical grid) that the solver cannot take its first step, as the C++ engine does; before, the run stopped with "illegal input detected before taking any integration steps" ([#48](https://github.com/agent-issues/EvoTempo/issues/48)).
- `CladeSizeDistribution(nNode = )` solves the generating function at a few hundred nodes and interpolates it to the contour, so clade sizes in the millions take a minute rather than days; the default solves at every point, as before.  It gives Budd & Mann's Fig. 1B (0.498 against their "c. 0.5") and Fig. 4B, reported in `data-raw/validation-report/` ([#10](https://github.com/agent-issues/EvoTempo/issues/10)).
- Step sizes in `TempoMCMC()` and `MarginalMCMC()` adapt to at most log(100), so no scale move changes a parameter, the stem length or the root's height above its older child more than tenfold.  Before, the step of a weakly informed parameter grew without bound (that of s reached 12.8, and proposed s = 87, within 500 iterations of a penguin chain).  A seeded chain changes only from the first burn-in update that would pass the cap ([#48](https://github.com/agent-issues/EvoTempo/issues/48)).
- With `characters`, `TempoMCMC()` returns their log-likelihood at each sample in `charLL`, the last column of `samples`.  Coupled chains report the cold chain's, unheated.  Other columns and seeded chains are unchanged ([#48](https://github.com/agent-issues/EvoTempo/issues/48)).
- `TempoEquilibrium()`, and so the default root prior, is accurate when the generator's rates dwarf the growth rate.  `eigen()` lost the leading eigenvector once the rates passed about 1e13 (`location = "bm"` at s above about 10), and the prior could sit in the wrong bin: the log-likelihood of a three-tip tree fell from -6.3 to -43.3 between s = 13.70 and 13.75, and now varies smoothly (-6.06, -6.05).  The equilibrium is found by a bisection in which the generator's entries never cancel.  With `location = "mean"` the old prior was right to 1e-11 for s up to 3, the cap in every empirical analysis, so results there change only by round-off.  Above that it could also fail where bins have equal or nearly equal net rates: at beta = 0 its total-variation error on the default grid was 8e-7 at s = 3.75 and 1 at s = 5 (lambda 0.47, mu 0.136).  Equal net rates now give the stationary law exactly ([#59](https://github.com/agent-issues/EvoTempo/issues/59)).
- With `start = "origin"`, `TempoMCMC()` and `SampleTempoPaths()` accept a sampled ancestor at the root, as the fossilized birth-death model (and RevBayes, in 31.5-41.6% of penguin posterior draws) allows: `saJump` turns a fossil child of the root into the sampled ancestor that bears it, the root moving down to the fossil's age below the fixed origin, and back, the root rising uniformly towards the origin; `fossilAge` moves a sampled ancestor at the root, and the root with it, below the origin.  `TreeLikelihood()` and the path machinery already allowed one in both engines.  Before, the samplers stopped on such a tree and never proposed one, so their posteriors were those of the FBD model restricted to trees without a root sampled ancestor.  A crown start (`start = "root"`) still rejects one.  Seeded chains with a crown start are unchanged; with an origin, a chain is unchanged until `saJump` picks a fossil tip that is a child of the root ([#112](https://github.com/agent-issues/EvoTempo/issues/112)).
- The R engine of `TreeLikelihood()` (and so `MarginalMCMC()`) also renormalises D on a branch along which D dips below the floor `min(atol / rtol, 1e-2)` and recovers, as the C++ engine does; before, it re-solved only a branch whose D *ended* below the floor, and the engines could then differ (by 5e-3 nats on a constructed two-bin case).  A branch on which D stays above the floor is integrated exactly as before, so values on ordinary trees and seeded chains are unchanged ([#164](https://github.com/agent-issues/EvoTempo/issues/164)).  In the C++ engine the in-branch rescaling divides the solver's stored collocation polynomial by max D rather than multiplying by its reciprocal, which cannot overflow ([#165](https://github.com/agent-issues/EvoTempo/issues/165)).  On long-branch trees, `TreeLikelihood(character = )` agrees with the factorised FBD x Mk likelihood at beta = gamma = 0 and with rung 4b's importance-sampling identity at beta = gamma = 1; validation rungs 4, 4b and 7 evaluate `TreeLikelihood()` only where #90 changed nothing, so their results stand ([#166](https://github.com/agent-issues/EvoTempo/issues/166)).
- `TreeLikelihood()` (and so `MarginalMCMC()`) keeps D accurate on long branches where it decays by many orders of magnitude.  D is integrated scaled to max 1 from the start of each branch; once it fell below the solver's absolute tolerance `atol` the error was no longer controlled, and the likelihood could be wrong by tens to hundreds of nats at the default tolerances (+65 nats on a three-tip tree with ~300-unit branches; +10 nats on the trilobite start tree with a 100-Myr stem, psi 0.3).  Both engines now renormalise D to max 1 within a branch whenever its maximum falls below `min(atol / rtol, 1e-2)`, carrying the log of the factor, which is exact because D's equation is linear and homogeneous; the solver's error control on D is then relative.  Branches on which D stays above that floor are integrated as before.  `ExtinctionProbability()`, the E grid and everything `TempoMCMC()` scores are unchanged.  Results that used `TreeLikelihood()` or `MarginalMCMC()` as an exact reference on long-branch trees (validation rungs 4 and 7) may need re-running ([#90](https://github.com/agent-issues/EvoTempo/issues/90)).
- `FBDTreeLikelihood()` accepts `rho = 0` on a tree without extant tips (before, `NaN` from `0 * log(0)`), so it is a closed-form check for all-fossil trees; a tree with an extant tip and `rho = 0` gives `-Inf` under every conditioning ([#90](https://github.com/agent-issues/EvoTempo/issues/90)).
- `MkLikelihood()` stops with "Branch length above node v is not a finite number >= 0" when a branch below the root has a `NaN`, `NA`, infinite or negative length, in both engines and for matrices and `MkCharacters()` alike, and leaves a cached character likelihood as it was; before, the C++ engine read such a length as zero for ordered characters and gave `-Inf` or a finite value for unordered ones, and the R engine gave `NaN` or an unrelated error ([#113](https://github.com/agent-issues/EvoTempo/issues/113)).
- `MkCharacters()` reads a number with a leading zero (`"01"`, `"0/01"`) as an error rather than as one state, so a set written without braces is not misread; write sets as `"{01}"`, `"(01)"` or `"0/1"`. Its row names are matched to the tree's tips when the characters are scored: rows named by the tip labels in another order are put in the tree's order (before, an error), and, on a tree whose tip labels are not all whole numbers, rows whose names are all whole numbers (such as those left by subsetting a data frame) are taken in the order of the tips (before, an error unless they were exactly `1, 2, ...`); any other mismatch is an error. Rows named `1, 2, ...` on a tree whose tip labels are whole numbers are now matched by name rather than by position. `TempoMCMC()` matches the rows once, at the start ([#113](https://github.com/agent-issues/EvoTempo/issues/113)).
- Bins are checked in both engines with the same messages: the R engine now checks every function whose C++ twin does (bridges, branch and clade draws, transfers, path weights, exact and bridge path densities, tip and node weights), a bin that is not a whole number stops ("Bin 1.5 is not a whole number") instead of being truncated, as do an infinite bin, one beyond the integer range, one that is not a number and a bin argument that is not a single value, an `NA` bin is reported as "Bin NA", and `.SampleBranch(end = 0)` stops rather than drawing the end bin. Drawing paths on a tree with an origin from messages without `top` stops instead of crashing R, and so does a clade draw at a node outside the tree. The R `.LogAugmented()` no longer scores the bin of a sampled-ancestor tip (which equals that of the node bearing it), as the C++ engine does not: a bin of 0 there misaligned the tip terms, and one above K stopped with a subscript error; it must still be a whole number ([#151](https://github.com/agent-issues/EvoTempo/issues/151)).
- The Bayes-factor scripts of the penguin, trilobite and Hymenoptera pipelines and `LogTreeDensity()` in `data-raw/rung7-power.R` score a state as impossible (`-Inf`) only when the model cannot evaluate it numerically (`infeasibleProposal`), and the prior-check oracles (`check-prior.R`) of the trilobite and Hymenoptera pipelines only when `TreeLikelihood()`'s solver fails; any other error stops ([#151](https://github.com/agent-issues/EvoTempo/issues/151)).
- The C++ kernels that take a stored state (`.LogAugmented()`, `.CharacterLengths()`, the path weights, bridge densities and bridge draws) and the R `.LogAugmented()` and `.CharacterLengths()` stop with "Bin k out of range for a model with K = n bins" when a bin of the state lies outside the model's grid (and on a path whose bins do not match its jump times), instead of reading past its arrays (a K = 51 state scored on a K = 26 model segfaulted, [#140](https://github.com/agent-issues/EvoTempo/issues/140)).
- The cache self-check (`EVOTEMPO_CACHE_CHECK=1`) also compares the stored augmented density with its value on a frozen model rebuilt for the current tree, to 1e-3 nats plus 1e-8 of its size; after an accepted tree move the stored value rests on the model of the old node ages, which differs by the interpolation error of E (at most 1.5e-5 nats measured, [#135](https://github.com/agent-issues/EvoTempo/issues/135)).
- Metropolis-coupled chains keep the cached augmented density current: heated levels drawn at the start recompute it for their new paths, and the cache self-check (`EVOTEMPO_CACHE_CHECK=1`) compares each level's character likelihood at that level's heat.
- `TempoMCMC()` runs Metropolis-coupled chains with `nChain > 1`: heated
  levels power the character likelihood, adjacent levels swap every
  `swapInterval` iterations, and swap rates are returned in `swaps`
  ([#110](https://github.com/agent-issues/EvoTempo/issues/110)).
- `TempoEquilibrium()` raises an `infeasibleProposal` condition when `Q`, `lambda` or `mu` is not finite, instead of failing with "missing value where TRUE/FALSE needed"; MCMC moves that catch `infeasibleProposal` now reject such proposals.
- The internal categorical draw (`.Sample1()` in R, `Sample1()` in C++) clamps the drawn index to `length(w)`.  When the total weight is subnormal, `u * total` can round up to `total`, and the draw returned `length(w) + 1` ("Bin 122 out of range" at K = 121, zMax = 6); the C++ `Bridge()` used that index unchecked and now stops with an error if it is out of range.  `.Sample1Cpp()` is exported to R for testing; regression tests in `test-Sample1.R`.
- Bridges (`.Bridge()` in R, `Bridge()` in C++) treat a neighbour's spectral sum `S_c = sum_k V[c, k] V[j, k] J_k` as zero when `|S_c| <= 4 * K * .Machine$double.eps * max_k |J_k|` (factor 4 is `.kBridgeSpectralFloorFactor`, `kBridgeSpectralFloorFactor`). Before, whether a bridge was feasible could hang on the sign of round-off and differ between builds. The factor of 4 is 23 times the largest round-off measured on the test fixtures and on 1080 K = 51 slices of production chains; a factor of 100 threw away real mass ([#136](https://github.com/agent-issues/EvoTempo/issues/136)).
- `.FrozenLikelihood()`, `.LogAugmented()` and `.PruneTree()`, in both engines, return `-Inf` without a warning when a `sum(prior * ...)` is not positive, instead of the log of a signed round-off ("NaNs produced" on a Hymenoptera (1, 0) chain at K = 51, [#136](https://github.com/agent-issues/EvoTempo/issues/136)).
- `.PathMove()` rejects a proposal whose log ratio is not finite, as every other move does, instead of stopping with "missing value where TRUE/FALSE needed" ([#136](https://github.com/agent-issues/EvoTempo/issues/136)).

- Package scaffold.
- dCET numerics: `TempoGrid()`, `TempoGenerator()` (central, upwind, square-root
  approximation), `BuddMannGenerator()`, `BinRates()`, `ExtinctionProbability()`,
  `FBDExtinction()`, `DiversityMoments()`, `SurvivorDiversity()`,
  `TempoDistribution()`, `TempoEquilibrium()`, `AncestralTempo()`,
  `BranchExpectation()`, `BranchDurationDensity()` and `CladeSizeDistribution()`
  ([#1](https://github.com/agent-issues/EvoTempo/issues/1)).
- Forward simulators `SimulateDCET()` (exact) and `SimulateCET()` (exact in
  tempo-time), with fossil sampling, removal and extant sampling;
  `ReconstructedTree()`, `BranchClock()` and `SimulateCharacters()`
  ([#2](https://github.com/agent-issues/EvoTempo/issues/2)).
- Marginal dCET tree likelihood: `TempoTree()`, `DCETModel()` and
  `TreeLikelihood()` (extant sampling, fossil tips, sampled ancestors, fossil
  sampling, removal, root or origin start, crown/survival conditioning), and the
  closed-form `FBDTreeLikelihood()`
  ([#3](https://github.com/agent-issues/EvoTempo/issues/3)).
- Data-augmented inference on fixed time trees: `TempoMCMC()` (FFBS on a
  frozen-extinction proposal, endpoint-conditioned bridges by direct sampling,
  node, tip and branch path moves, exact Metropolis-Hastings correction,
  parameter random walks), `MarginalMCMC()` on the exact marginal likelihood,
  `SampleTempoPaths()` (importance-weighted stochastic mapping) and
  `TempoPriors()` ([#4](https://github.com/agent-issues/EvoTempo/issues/4)).
- Characters and time-tree moves: `MkLikelihood()` (pure-R Mk pruning, a
  stand-in for the MkPrime kernels); `TempoMCMC()` gains characters on
  tempo-weighted branch lengths and moves on node ages, fossil ages within
  stratigraphic ranges (`TempoTree(ranges = )`), subtree position and
  sampled ancestor <-> tip; `TreeLikelihood(character = )` gives the exact
  product-space likelihood of one character, and `MarginalMCMC()` accepts it
  ([#5](https://github.com/agent-issues/EvoTempo/issues/5)).
- C++ engine (`engine = "cpp"`, the default; `TempoEngine()`): the marginal
  tree likelihood, extinction probabilities and the E grid by a stiff Radau
  IIA solver; frozen messages, FFBS path draws, bridges, the augmented
  density and exact/frozen weights; and `MkLikelihood()` by the MkPrime
  header kernels (`LinkingTo: MkPrime`).  `engine = "R"` keeps the pure-R
  reference; seeded samplers draw identical paths in either engine
  ([#16](https://github.com/agent-issues/EvoTempo/issues/16)).
- `TempoMCMC()` gains `joint` moves, which propose a parameter together with a
  fresh FFBS draw of every path; without them `theta` mixes too slowly for
  reliable posterior tails, especially with characters
  ([#20](https://github.com/agent-issues/EvoTempo/issues/20)).
- Faster `TempoMCMC()` with the C++ engine, about a third less time per
  iteration on the rung-6 SBC workload: the E grid is interpolated from the
  stiff solver's continuous output instead of stopping at every grid age; slice
  eigendecompositions use LAPACK's tridiagonal solver; `rate` proposals reuse
  the frozen model; bridges skip two redundant root-finder evaluations
  ([#26](https://github.com/agent-issues/EvoTempo/issues/26)).
- Faster tempo-path draws with the C++ engine: bridge jump times come from a
  safeguarded Newton-Halley iteration instead of Brent's method (about 2.5
  instead of 7.9 evaluations per jump), so the FFBS tree draw takes ~40 % less
  time ([#26](https://github.com/agent-issues/EvoTempo/issues/26)).
- `TempoMCMC()` tree moves run in C++: `nodeAge`, `slide` and `saJump` are
  two to two-and-a-half times faster
  ([#26](https://github.com/agent-issues/EvoTempo/issues/26)).
- `TempoMCMC()` and `MarginalMCMC()` reject a proposal for which the stiff E
  solver fails, rather than stopping; such parameters are given zero density.
  The `saJump` move is a no-op on trees without fossils
  ([#36](https://github.com/agent-issues/EvoTempo/issues/36),
  [#37](https://github.com/agent-issues/EvoTempo/issues/37)).
- `TempoMCMC()` gains a `shift` move, which moves every tempo bin up or down by
  one and rescales `rate`, `lambda`, `mu`, `psi` and `theta` by their tempo
  exponents so that the character likelihood is unchanged; a default move
  schedule, `TempoMoves()`, which with characters omits the whole-tree `tree`
  and `joint` draws (almost never accepted) and runs local path moves in
  proportion to the tree; fractional move counts; and `minAcceptance`, which
  drops `tree` and `joint` after burn-in, with a warning, when their
  acceptance over at least 100 burn-in proposals is below it and another
  move still updates every path; pass `minAcceptance = 0` to keep a fixed
  schedule such as `moves = c(tree = 1)`.  The default `moves` is now
  `TempoMoves()` ([#19](https://github.com/agent-issues/EvoTempo/issues/19),
  [#50](https://github.com/agent-issues/EvoTempo/issues/50)).
- `TempoMCMC()` reports `acceptance` for the sampling phase only, with burn-in
  rates in `burninAcceptance` (acceptance rates in results committed before
  this change include burn-in); `TempoMoves()` and `TempoMCMC()` reject invalid
  `local`, `moves` and `minAcceptance`
  ([#50](https://github.com/agent-issues/EvoTempo/issues/50),
  [#53](https://github.com/agent-issues/EvoTempo/issues/53)).
- `TempoMCMC()` supports `start = "origin"`, with a tempo path on the stem from
  the origin to the root, and moves the start age: `rootAge` (crown start)
  and `originAge` (origin start), with priors in `agePriors`; with an origin,
  `nodeAge` also moves the root.  Samples gain `rootAge` (and, with an origin,
  `originAge` and the origin bin `originBin`), and `logPost` includes the
  start-age prior when the start age moves
  ([#18](https://github.com/agent-issues/EvoTempo/issues/18),
  [#56](https://github.com/agent-issues/EvoTempo/issues/56)).  `TempoMCMC()`
  stops on a start age outside the support of its prior, and
  `TempoMCMC()` and `SampleTempoPaths()` on a sampled ancestor at the root
  ([#55](https://github.com/agent-issues/EvoTempo/issues/55)).
- `MkCharacters()` prepares empirical character matrices for `MkLikelihood()`
  and `TempoMCMC()`: a number of states per character, ordered characters
  (RevBayes `fnOrderedRateMatrix()`), ambiguity sets such as `{01}`, the Mkv
  correction per missing-data mask (`coding = "variable"`, as RevBayes
  `dnPhyloCTMC(coding = "variable")`), and discrete Gamma rates among
  characters (`nRateCat`; `GammaRates()`, as RevBayes `fnDiscretizeGamma()`).
  The C++ engine scores them with MkPrime `Pruner`s.  In `TempoMCMC()` the
  Gamma shape is `start$alpha`, free with a prior in the new argument
  `charPriors` and its own move, and is logged as the `alpha` column of
  `samples`.  Chains on plain character matrices are unchanged
  ([#97](https://github.com/agent-issues/EvoTempo/issues/97),
  [#47](https://github.com/agent-issues/EvoTempo/issues/47)).
- `TempoMCMC()` tree move `fnpr`: fixed-node-height prune and regraft onto a
  nearby lineage, chosen within a log-uniform MRCA-age threshold, so that it
  mixes local (narrow-exchange-like) and global rearrangements
  ([#110](https://github.com/agent-issues/EvoTempo/issues/110)).
- The C++ engine of `MkLikelihood()` caches partial likelihoods per character
  matrix between calls, so a `TempoMCMC()` proposal recomputes only the nodes
  whose subtree or child branch lengths changed; results are bitwise those of a
  full evaluation.  `options(EvoTempo.mkCache = FALSE)` turns the cache off.
  On the penguin data the cache saves 5-15% of an iteration; the penguin
  pipeline's Mkv correction, now computed in C++, gives most of a 1.7-1.9x
  speed-up ([#110](https://github.com/agent-issues/EvoTempo/issues/110)).
- Character matrices that are always scored together (the partitions of a
  dataset) can be registered once and scored in one C++ call (internal
  `.MkSet()`, `.MkSetLogLik()`), which removes most of the fixed cost of a
  cached evaluation; the penguin pipeline uses it, to the same values bit for
  bit, and runs 14-28% faster per iteration (two machines)
  ([#110](https://github.com/agent-issues/EvoTempo/issues/110)).
- Faster `TempoMCMC()`: moves apply each time slice's kernel from its
  eigenpairs (from LAPACK's `dstevr`) instead of forming transfer matrices,
  the upward pass runs only for `tree` and `joint` moves, and a start-age move
  computes only the slices its bridges cross.  On the penguin data, on one
  core, an iteration takes 0.13 s instead of 0.17 at K = 26, 0.22 s instead
  of 0.40 at K = 51, and 0.63 s instead of 2.0 at K = 101.  Seeded chains
  differ from those of earlier versions, because `dstevr`'s eigenpairs round
  differently from `eigen()`'s; with the same eigenpairs they are the same
  bit for bit.
  `EVOTEMPO_CACHE_CHECK=1` checks the cached values before every move
  ([#126](https://github.com/agent-issues/EvoTempo/issues/126)).
- Faster character likelihood on `MkCharacters()` partitions with the C++
  engine: each partition keeps its pruner between calls, so a proposal
  recomputes only the partials its tree change touches (all of them after a
  `rate` or `alpha` change), to the same value bit for bit; the pruners are
  rebuilt after a checkpoint is restored.
  `EVOTEMPO_MK_CACHE_CHECK=1` checks each call against a fresh evaluation.
  A Hymenoptera (1, 0) iteration at K = 26 takes 0.63 s instead of 1.03
  ([#126](https://github.com/agent-issues/EvoTempo/issues/126)).
