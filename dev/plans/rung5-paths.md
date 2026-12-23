# Rung 5: tempo paths against the forward simulator, pre-registered

Committed before the run. Part of #5: the specification (section 10) asks for path statistics as well as tree statistics.

## Design

**Script.** `data-raw/rung5-paths.R [nCore]`. The set-up is that of `rung5-fixed-parameters.R` at the default grid (K = 26 on
[-5, 5], mean-rate model): crown age 4, three sampled extant tips, two fossils, rho = 0.5, parameters fixed at the rung 5
prior medians.

| Arm | Size | Seeds |
|---|---|---|
| Simulator: histories that meet the counts, both crown daughters with a sampled extant descendant | 16 x 500 | 61 001-61 016 |
| `TempoMCMC()` without characters, every tree move (`slide` and `fnpr` among them) | 32 chains x 8000, burn-in 200 | 62 001-62 032 |

**Path statistics**, over the branches of the sampled tree below the root:
- the share of tree length spent in each bin, for bins with a simulated share of at least 0.001;
- the number of jumps: its mean, its mean square, and the mean number per branch of positive length.

The simulator's come from the same code that maps a history to the sampled tree (`ReconstructedTree()`), with
`BranchClock()` replaced by the time in each bin and by the count of jumps.

## Decision rule

z = difference of means / sqrt(SE of the simulations^2 + (SD of the chain means / sqrt(32))^2).

**Pass:** abs(z) < 3.5 for every statistic (family-wise error of at most about 4% for 25 tests, by Bonferroni with the t
distribution). The run is not lengthened or repeated, whatever the result.

## Not covered

The gamma statistic and imbalance. (This plan first said that the number of cherries fixes them. That is wrong: gamma
depends on node ages, and the fossils add shapes. They are tested in `rung5-shape.md`.)

## Result (2026-12-23)

**Pass:** 13 bins reached the threshold, so there were 16 tests; the largest abs(z) is 2.05
(`data-raw/rung5-paths-results/result.csv`). Mean number of jumps: 26.13 (SE 0.13) simulated, 26.01 (0.02) sampled.

The shift that would reach z = 3.5 is 1.7% for the mean number of jumps, 3% for the share of the central bins, and up to
44% for the rarest bin tested (bin 8). `simulations.csv` holds the means and SDs of each batch of simulations. The plan was committed before
the run, but pushed with the results, so only local records show the order.
