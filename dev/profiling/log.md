# Profiling log

One entry per round. Findings that need someone else's attention are GitHub
issues labelled `profiling` (the issue number is the finding's id); fixes made in
the round itself are recorded here and in the fixing PR only.

## Round 1 — 2026-10-16 — `TempoMCMC()` on the rung-6 SBC workload

**Target.** The full `TempoMCMC()` iteration, because the queued compute (#21:
full-size rung-6 SBC on Hamilton, with `joint` and tree moves) is a long run of
exactly this loop. Drivers: `drivers/fixture-rung6.R` (one rung-6 replicate:
25 tips, 5 fossils, 3 sampled ancestors, 30 binary characters, K = 16,
z in [-3, 3], nSlice = 16, six free parameters), `drivers/tempo-mcmc.R` (the
chain; move sets `all` = #21 design, `rung6` = current `data-raw/rung6-sbc.R`),
`drivers/tempo-components.R` (each building block timed alone; runs on Hamilton
too), `drivers/egrid-accuracy.R` (E-grid error against a tight reference and
lsode).

**Environment notes.**
- The profile skill's `build-symboled-lib.ps1` installed with
  `--no-byte-compile`; the R JIT then compiled package closures during the run
  and appeared as ~14 % `cmpfun` time. Fixed in the skill (byte-compiles now);
  all numbers below are from byte-compiled builds.
- The installed MkPrime (May 2026) predates `inst/include`; local builds use
  headers from `agent-issues/MkPrime@main` staged in `dev/profiling/.deps-lib`
  (git-ignored). CI installs MkPrime from `Remotes:`, so nothing changes there.
- Windows `Rprof` ticks at ~16 ms whatever `interval` says: shares are valid,
  absolute times are not. `.PathSummary()` / `.TreeStats()` run once per stored
  sample, so `thin = 1` in the driver inflates them ~50x relative to the SBC
  (`thin` ~48); they are not targets.

**Where the time went (before).** Windows, `all`, Rprof of the chain alone:
C++ ~75 % of the iteration — `.SampleTreeCpp` 27 %, `.EGridCpp` 22 %,
`.MessagesCpp` 7 %, `.LogWeightCpp` 5 %, `.ExtinctionCpp` 3 %; R `eigen()` in
`.AddSlices()` 4 %. By move: `joint` 56 % (six parameters x [E grid, slices,
messages, FFBS draw]), parameter sweep 17 %, tree moves 10 %, path moves 10 %.
VTune (EvoTempo.dll): `.SampleTreeCpp` is ~45 % MinGW's statically linked x87
`exp` (`_expl_internal`) inside `Bridge`'s Brent root-finder; `.EGridCpp` is
Radau steps (`_divdc3` complex division, banded LU, right-hand sides);
`.Call` marshalling (`strcmp`, `Rf_translateChar`, `malloc` from rebuilding
`FrozenSet` / `Msg` / `TreeView` per call) ~5-6 %.

**Linux cross-check (Hamilton, gcc 14.2, R 4.5.1, `test` partition).** 85 ms
per `all` iteration, 30 ms per `rung6` iteration. `.SampleTree` is 3.3x faster
than on Windows against ~1.7-1.9x for everything else, confirming the x87 `exp`
cost as a MinGW artefact; on Linux the E grid is the top target (~30 % of `all`,
~42 % of `rung6`), then path draws (~18 %) and slices (~12 %).

**Fixed this round** (PR from branch `profile-tempo-mcmc`; no issues filed):

1. *`rate` proposals rebuilt the frozen model.* `rate` does not enter E or the
   generator, yet each `rate` proposal in the parameter sweep and in `joint`
   recomputed `.Precompute()` (and in `joint` also `.AddSlices()` and
   `.Messages()`). Sets now carry a key (E parameters and node ages,
   `.SetKey()`); equal keys reuse the set. Bit-identical chains (checked on 40
   `all` iterations and by a test that forces recomputation).
   Windows `all`: 206 -> 187 ms/iter (-9.5 %).
2. *E grid stopped at every output age.* `.EGridCpp()` integrated to each of
   the ~490 grid ages (504 Radau steps; 66 natural steps cover the same span).
   It now steps freely and interpolates with Radau IIA's continuous output (the
   collocation polynomial, as RADAU5's CONTR5). That output has stage order 3,
   so the solver runs at a 100x tighter tolerance; at rtol = 1e-10 the grid's
   error against a 1e-13 reference is then 2-4e-10 in E (forced steps:
   0.9-18e-10; lsode, the R engine: 3.4-14e-10) across the fixture, the
   default grid, theta = 2, and lambda = 2 over 30 time units
   (`drivers/egrid-accuracy.R`). Steps 504 -> 134 (fixture). Micro-bench
   (bench::mark, Windows): 3.49 -> 1.20 ms (K = 16), 5.4 -> 2.25 ms (K = 26).
3. *`eigen()` per slice.* `.AddSlices()` now computes E at the slice midpoints
   and the tridiagonal eigendecompositions in C++ (`src/slices.cpp`, LAPACK
   `dstev`) when the engine is `cpp`; the R engine keeps `eigen()`.
   Eigenvalues agree to 1e-12, rebuilt matrices to 1e-12 (test-Engine.R).
   Linux: 1469 -> 477 us per call.
4. *Brent's end points re-evaluated.* `Bridge()` passed F(0) and F(remain) to
   the root-finder by evaluating J again (2K transcendentals each), although
   J(0) = 0 and J(remain) is the vector that gave the pick weight. Now passed
   directly: bit-identical draws (checked on a 40-iteration chain).
   `.SampleTree()` 7.1 -> 5.25 ms (Windows), 2.19 -> 1.91 ms (Linux).

Cumulative, interleaved A/B x3:

| Platform | `all` ms/iter | `rung6` ms/iter |
|----------|---------------|-----------------|
| Windows (MinGW) | 129 -> 89 (-31 %) | 41.6 -> 29 (-30 %) |
| Linux (Hamilton, gcc) | 83.8 -> 54.3 (-35 %) | 29.0 -> 18.8 (-35 %) |

No OS trade-off: every change is faster on both. Against the old build, a
60-iteration `all` chain makes identical accept/reject decisions; `logPost`
differs by <= 3e-12 relative. Full test suite passes (4236 expectations);
changed files at 100 % line coverage except pre-existing gaps (Radau
Newton-failure and step-rejection branches; R `.Bridge()` infeasible branch).
`data-raw/rung4b-likelihood-check.R` rerun on both grids: importance-sampled
and exact likelihoods move by <= 5e-10, z-scores by < 1e-7; result files
updated. Not rerun (multi-hour cluster jobs): rungs 3, 4a, 5, 6 and the
default-grid validation; the changes move log densities by ~1e-10, far below
their Monte Carlo error.

**Where the time goes now (Linux, `all`, 54 ms).** `joint` ~44 % (per
parameter: E grid 0.77, slices 0.48, messages 0.73, tree draw 1.9 ms), tree
moves ~17 % (`nodeAge` 2.6, `slide` 3.8, `saJump` 2.6 ms, pure R), parameter
sweep ~13 %, path moves ~13 %. The tree draw (focus area 2) and the R tree
moves (focus area 7) are the next targets.

**Measured but not changed.**
- *Bridge root-finding* (focus area 2): Windows-heavy because of x87 `exp`.
  Cheaper evaluations by hoisting `exp(lambda remain)` out of J are unsafe
  (0 x inf at the default grid). About 5-6 Brent evaluations remain per jump;
  a bracketed Newton step using the integrand (a by-product of the same
  transcendentals) should cut them to ~3, at the price of jump times that
  differ from the R engine's `uniroot()` at ~1e-12 (within test tolerance).
- *Marshalling* (focus area 6): belongs to #26 item 1 (state held in C++).
- *Survival solve* (focus area 8): a second E solve with psi = 0 when
  `condition = "extant"`; cannot reuse the E grid.

## Round 2 — 2026-10-16 — bridge jump times (focus area 2)

**Target.** `.SampleTree()`, the FFBS tree draw: after round 1 the largest
single kernel (1.9 ms per call on Linux, ~25 % of an `all` iteration with the
`joint` redraws; ~5-6 ms on Windows, where about half was MinGW's x87 `exp`).
Each jump time in `Bridge()` solved F(tau) = sum_k cf_k J_k(tau) - target with
Brent's method, at K `exp` + K `expm1` per evaluation.

**Measured first.** Replaying the root problems met in 20 seeded `.SampleTree()`
draws on the fixture (6.5k jumps at K = 16; 6.8k at the default grid, K = 26,
z in [-5, 5]): Brent takes **7.9 evaluations per jump**, not the 5-6 estimated
in round 1. Prototypes in R on the same problems (errors against a 1e-15 * span
reference):

| Root finder | Evaluations per jump (K = 16 / 26) | Max | Max error / span |
|-------------|-----------------------------------|-----|------------------|
| Brent (before) | 7.93 / 7.91 | 17 | -- |
| Newton, regula-falsi start, step stop | 5.30 / 5.28 | 11 | 3e-13 |
| Newton-Halley, predicted-error stop | 2.85 / 2.85 | 7 | 5e-13 |
| + Newton start from the nearer end (adopted) | 2.47 / 2.46 | 7 | 5e-13 |

Halley without a progress guard took up to 21 evaluations on exponential-shaped
jump densities (start in the flat tail, steps shrinking); bisecting when a step
fails to halve the last move fixes that.

**Fixed this round.** `JumpTime()` (`src/paths.cpp`) replaces Brent (`Zeroin()`,
`Clamp()` removed). F' is the jump-time density
sum_k cf_k exp(gaa tau + lambda_k (remain - tau)); F'' and F''' multiply its
terms by rd_k and rd_k^2, so all three come with F from the same
transcendentals. The start is a Newton step from the nearer end, using
F'(0) = sum cf_k exp(lambda_k remain) and F'(remain) = exp(gaa remain) sum cf_k.
Both are by-products of the J(remain) pass: for rd_k > 0,
exp(lambda_k remain) = exp(gaa remain) (1 + expm1(-rd_k remain)) is computed as
a plain value, never as a factor against expm1(rd_k tau). If the start leaves
(0, remain), regula falsi.

Steps are Halley where its denominator 1 - step F''/(2F') lies in (0.5, 2), and
Newton otherwise. A step that leaves the bracket or fails to halve the last move
is replaced by bisection. The iteration stops when the predicted error of the
new iterate is below tol / 2 (tol = 1e-12 * span, as before): |step| for Newton,
Halley's cubic error term for a Halley step within 1e-4 * span (a cap that costs
0.02 evaluations per jump). In the prototype every exit was by predicted error;
none hit the width test or the 100-iteration cap.

Evaluations also got cheaper: the rd_k <= 0 terms reuse exp(lambda_k remain)
across evaluations, and the J(remain) pass computes exp(gaa remain) once instead
of once per rd_k > 0 term. Both are bit-identical. The rd_k > 0 terms keep the
combined exponential: hoisting exp(lambda_k remain) out of them gives 0 x inf at
the default grid. The R engine keeps `uniroot()`.

**Correctness.**
- **RNG:** pick weights are bit-identical, and the root finder draws nothing, so
  random-number consumption is unchanged.
- **C++ vs R:** jump times agree with R's `uniroot()` to <= 4.7e-13 of the
  branch length over 26.7k jumps (40 seeded tree draws per grid), with no bin or
  path mismatches. The old build was bit-identical to R.
- **Same-seed 60-iteration `all` chain vs the round-1 build:** identical
  acceptance; samples within 3.1e-12 relative.
- **New test (`test-Engine.R`):** a diagonal slice gives eigenvalue ties
  (rd = 0 exactly, the one uncovered arm of the J(remain) pass) and a one-jump
  bridge with a closed-form time, checked in both engines at 1e-10.
- **Coverage:** changed lines 102/102 (covr on `test-Engine.R` and
  `test-Paths.R`).
- **Rung 4b:** `data-raw/rung4b-likelihood-check.R` rerun on both grids
  (Hamilton). Importance-sampled likelihoods move <= 2.1e-14 and z-scores
  <= 2.2e-12, the same size as the platform round-off in the unchanged exact
  likelihood (7e-15). Result files updated.

**Timings.** Interleaved A/B (A = round-1 build), medians:

| | Windows (MinGW), 5 repeats | Linux (Hamilton `test`), 5 repeats |
|---|---|---|
| `.SampleTree()` us | 6500 -> 3600 (-45 %) | 1906 -> 1109 (-42 %) |
| `tree` move us | 6094 -> 3086 (-49 %, 3 repeats) | 2594 -> 1813 (-30 %, 3 repeats) |
| `all` ms/iter | 134.8 -> 111.2 (-17 %) | 54.2 -> 50.1 (-7.6 %) |
| `rung6` ms/iter | 44.4 -> 39.1 (-12 %) | 18.8 -> 18.1 (-3.7 %) |

B was faster in every paired repeat on Linux, and in every `.SampleTree()` and
`all` repeat on Windows (`rung6` tied in two of five). No OS trade-off.

The Windows machine was loaded throughout (other sessions' R jobs): absolute
times are ~50 % above round 1's, and a second Windows `.SampleTree()` A/B in
the component driver gave 5703 -> 2148 us. Linux numbers are the reference.
`tempo-components.R` now times batches of at least 0.5 s on Windows: its 50 ms
batches were quantised to a factor of two by the ~16 ms clock.

One regression in unchanged code: `.Messages` went 828 -> 859-875 us on Linux
(3 of 3 repeats). It lives in the same translation unit, so this is likely
layout or inlining; it costs ~0.2 ms per `all` iteration against ~4 ms gained.
Windows showed no consistent change.

**Where the time goes now (Linux).** The tree draw is 1.1 ms. `joint` per
parameter: E grid 0.77, slices 0.47, messages 0.86, tree draw 1.1 ms. Tree moves
(`nodeAge` 2.7, `slide` 3.7, `saJump` 2.5 ms, pure R; focus area 7, #26 item 4)
are now the largest block outside `joint`; the E grid and messages are the next
C++ targets.

**Measured but not changed.**
- *The rest of `Bridge()`:* per-position neighbour coefficient vectors are
  allocated afresh (`std::vector` per neighbour per jump). Not profiled; small
  next to the transcendentals.
- *R `.Bridge()`:* keeps `uniroot()`. The engines now agree to ~tol rather than
  bit for bit, which `test-Engine.R` already allows (paths at 1e-9).


## Round 3 — 2026-10-16 — tree moves (focus area 7)

**Target.** The `nodeAge`, `slide` and `saJump` moves of `TempoMCMC()`
(#26 item 4): ~17 % of an `all` iteration on Linux after round 1, and the
full-size SBC (#21) proposes each once per iteration. Drivers unchanged
(`tempo-components.R`, rows `move_*`; `tempo-mcmc.R`, move set `all`);
`tempo-components.R` now takes `EVOTEMPO_MINTIME` (seconds per timing batch),
because at the default 0.05 s Windows' 15.6 ms timer quantises every row.
`move_fossilAge` stays at ~0.02 ms: the fixture's fossil ages have no ranges,
so the move has no candidates.

**Where the time went (before).** Rprof of 400 calls per move (Windows): ~40 %
in `.Call` marshalling, as each C++ kernel rebuilds the frozen model from the R
list (`.PiecesCpp` alone 23 % self time); a `slide` proposal made ~26 such
calls (`.Pieces()`, `.SampleBranch()`, `.PathWeight()` per branch, in the
`Redraw` / `OldQ` loops and in `.NodeLogWeights()`). Pure R took most of the
rest: `.LogTransferRow()` 13-15 %, `.LogPathExact()` 9-12 %, `.Rebuild()`
10-12 % (0.62 ms per call), `.TipValues()` 11 % of `saJump` (0.26 ms per call,
for one row of the matrix it builds).

**Merge note (2026-10-17).** Developed in parallel with round 2 and merged
after it. The timings and checks below compare against the round-1 build,
without round 2's root finder; since the merge, `.DrawBridges()` uses round 2's
`JumpTime()`, so bridge draws inside tree moves are faster than measured here.

**Fixed this round** (branch `tree-moves-cpp`; no issues filed): `src/tree_moves.cpp` ports
`.LogTransferRow()`, `.LogTransferCol()`, `.LogPathExact()`,
`.TipLogWeights()`, `.NodeLogWeights()`, `.DrawTip()`, `.LogTipQ()` and
`.Rebuild()`, and two composite kernels, `.DrawBridges()` and `.LogBridges()`,
replace the per-branch loops of `.ProposeTreeMove()`, so that each reads the
frozen model once per call rather than once per branch and kernel. The R
versions remain the `engine = "R"` reference. Arithmetic follows the R code
term by term (long-double sums where R's `sum()` uses them, the reference-BLAS
order for `%*%`): on the test fixture every kernel matches R to the last bit
(Windows), and seeded `.DrawBridges()` / `.DrawTip()` draws consume the same
random numbers. Seeded `all` chains do not change between the round-1 build and
this one: identical samples over 60 iterations (Windows), identical final
`logPost` to 12 digits over 40 iterations (Linux, x3).

Interleaved A/B x3, medians:

| Platform | `nodeAge` ms | `slide` ms | `saJump` ms | `all` ms/iter |
|----------|-------------:|-----------:|------------:|--------------:|
| Windows (MinGW) | 6.25 -> 3.05 | 8.59 -> 4.22 | 5.86 -> 2.38 | 134 -> 116 (-13 %) |
| Linux (Hamilton `shared`, gcc 14.2) | 2.81 -> 1.30 | 4.19 -> 1.66 | 2.78 -> 1.09 | 58.0 -> 51.7 (-11 %) |

No OS trade-off. On Linux the three moves now take 8 % of an `all` iteration
(17 % before). Changed lines at 100 % coverage (`src/tree_moves.cpp`,
`R/TreeMoves.R`); `src/paths.cpp` changed only its namespace.
`data-raw/rung5-fixed-parameters.R`: the chain half (seeds 9-16, 4000
iterations, both grids) rerun on Hamilton with both builds gives identical
chains; against the stored rejection simulations all eight summaries have
|z| <= 1.57 (stored chains: |z| <= 1.30), so the result files stand and were not
regenerated. The stored chains came from the R engine on Windows, which a local
rerun of seed 9 reproduces to 1.5e-8; on Linux the C++ chains drift from them
through round-off. The eight chains took 127 -> 53 s (K = 16) and
191 -> 92 s (K = 26).

**Where the time goes now** (Rprof, Windows, per move): `.DrawBridgesCpp`
25-35 % (bridge draws; Brent root-finding then, Newton-Halley since round 2),
`.NodeLogWeightsCpp` 11-18 %, `.LogAugmentedCpp` 11-15 % (current and proposed
state), `.MessagesCpp` 8-27 % (on acceptance), characters ~5 %; R glue
(`.ProposeTreeMove()`, `.Crossing()`, `.SlideNodes()`, `setdiff()`) < 10 %.

**Measured but not changed.**
- *Frozen-model construction per `.Call`* (focus area 6): ~35 us for
  `TreeView` + `FrozenSet` without slices, ~67 us with slices (Windows,
  `.SliceExpCpp()` with trivial work; `.Call` itself is 2 us). VTune puts it in
  Rcpp object churn, not data copies: `Rcpp_precious_preserve` / release
  (`Rf_cons`, `SETCDR`), `malloc`, and name lookups (`string::compare`,
  `strcmp`) for the four Rcpp temporaries of each of 16 slices. Viewing the
  E grid instead of copying it made no difference (51 vs 61 us, noise). A tree
  move still makes ~6 such calls. Fix with #26 item 1 (state held in C++), or
  sooner with a loader that reads the slices through raw `SEXP` access.
- *`.LogAugmented()` of the current state* is recomputed on every tree move
  (0.1 ms, Linux); caching it in the chain state would need every move to keep
  it current.

## Round 4 — 2026-12-24 — the empirical workloads at main 4316124 (#26)

**Target.** `TempoMCMC()` with the C++ engine on the penguin (1, 1) (55 tips,
201 characters) and Hymenoptera (1, 0) (113 tips, 343 characters) pipelines'
data, priors and moves, K = 26, after 300 burn-in iterations.  Windows, one
core, a loaded machine: read shares, not absolutes.  Driver:
`drivers/empirical.R`, which keeps the pipelines' hooks; these penguin runs
restored the package's own `.TreeStats()` and `MkLikelihood()`.

**Where the time went.** R code outside the C++ kernels: 25 % (penguins), 18 %
(Hymenoptera).  Kernels, penguins: E grid 18 %, characters 18 %,
`.LogAugmentedCpp` 9 %, `.CharacterLengthsCpp` 7 %, the second extinction solve
7 %.  Hymenoptera: characters 35 %, `.SampleTreeCpp` 14 %, `.LogAugmentedCpp`
8 %, `.DrawBridgesCpp` 5 %.  A penguin iteration makes about 630 kernel calls.

**Fixed this round** (seeded chains bit-identical):
- The augmented density was recomputed after every accepted path move, though
  no path move reads it: now once after the last repeat of each kind of move.
- Paths and tip types are read from R without Rcpp's temporaries.
- `.CharacterLengthsCpp()` takes exp(gamma x) once per bin, not per interval.
- `GammaRates()` is kept while `alpha` is unchanged.

Interleaved A/B x6 with the driver, user seconds per iteration, medians:
penguins 0.138 -> 0.121 (-12 %), Hymenoptera 0.327 -> 0.284 (-13 %); the new
build was faster in 11 of 12 pairs.  Other sets on the same machine gave -12 to
-18 % and -4 to -14 %, and four short penguin runs showed no clear gain, so read
it as about a tenth.

**Not done: the loop in C++ (#26 item 1).** The R share bounds its gain at about
a quarter of an iteration, plus the cost of rebuilding the frozen model in each
call.  It would replace the loop and the moves in `R/MCMC.R` and
`R/TreeMoves.R`, keep a second copy in R as the reference engine, and end the
hooks by which the empirical pipelines record, resume and add moves.

**Next by size.** The character likelihood, then the E solves (28 % of a penguin
iteration with the second extinction solve).  Any change to the solver's
tolerance changes results, so needs its own validation.

last_focus: 6
