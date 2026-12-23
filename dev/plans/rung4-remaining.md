# Rung 4: the two comparisons still open, pre-registered

Committed and pushed before the runs. Part of #4 (specification, section 10).

## 4a: time in each bin on each branch

**Script.** `data-raw/rung4a-branch-bins.R [nCore]`. Tree, true parameters and model of `rung4a-local-rerun.R` with
`location = "mean"`: K = 26 on [-5, 5], parameters fixed, no characters, 16 branches.

| Arm | Size | Seeds |
|---|---|---|
| `TempoMCMC()` with `node = 2, tip = 2, branch = 2` | 32 chains x 50 000, burn-in 100 | 44 001-44 032 |
| Reference: importance-weighted `SampleTempoPaths()` | 16 x 16 000 draws | 45 001-45 016 |

**Statistic.** The mean share of each branch spent in each bin, for every branch and bin where the reference is at least
0.01 (about 130). z = difference / sqrt((SD of the chain means / sqrt(32))^2 + SE of the weighted reference^2).

**Pass:** abs(z) < 4 in every cell (family-wise error of at most about 5% for 130 tests, by Bonferroni with the t
distribution).

## 4b: every parameter free, mean-rate model

**Script.** `data-raw/rung4b-all-free.R [nCore]`. Tree and binary character of the rung 4b fixture, K = 11 on [-2, 2],
mean-rate model with SqRA; lambda, mu, psi, theta, s and `rate` free, with the priors of `rung5-validation.R`.

| Arm | Size | Seeds |
|---|---|---|
| `TempoMCMC()` with `tree = 1, node = 2, tip = 2, branch = 2, joint = 1` | 32 chains x 20 000, burn-in 1000 | 53 001-53 032 |
| `MarginalMCMC()` on the exact product-space likelihood | 32 chains x 8000, burn-in 1000 | 54 001-54 032 |

**Statistic.** For each parameter and p in 0.05, 0.25, 0.5, 0.75, 0.95: the share of samples at or below the p-quantile
of the pooled marginal chains, augmented minus marginal, over its SE from the chain-to-chain SDs of both arms (30 tests).

**Pass:** abs(z) < 3.5 in every test (family-wise error of at most about 4%). The shift that would reach the limit is
reported for each test.

Neither run is lengthened or repeated, whatever the result.

## Before registration

Both scripts were tried with other seeds and short chains, which changed no design choice but the run lengths.
- 4a, 3 chains x 2000: largest abs(z) 8.2, with an SE from three chains. 12 chains x 6000: 2.2.
- 4b, 4 + 4 chains of 1500 and 800: largest abs(z) 5.7, with SEs from four chains; the other 28 of 30 were below 1.8.
