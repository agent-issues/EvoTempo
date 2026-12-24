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

## 4a: result (2026-12-24)

**Fail, narrowly:** the largest abs(z) of 131 tests is 4.24, against a limit of 4 (`data-raw/rung4a-branch-bins/result.csv`);
6 cells exceed the limit. The cells move together: the chains spend slightly too little time in the high bins. Averaged
over branches, mean log tempo is 0.017 below the reference (SE 0.005, z = -3.4; computed after the result was known). By single branch, z reaches -4.4.

An older run of the same design (`rung4a-local-rerun.R`, 32 chains x 50 000, at f507e1b) had the opposite sign: +0.007,
SE 0.005. The path code has changed since. So this is either chance or a small fault that is newer than that run.

## 4a: follow-up, pre-registered

Committed and pushed before its run; the result above stands whatever it shows.

**Script.** `data-raw/rung4a-offset.R [nCore]`: 96 new chains of the same length and moves, seeds 46 001-46 096, against
the same reference.

**Statistic, one only:** the offset of mean log tempo, averaged over the 16 branches; z from the SD of the 96 chain
means. If the offset is really -0.017, z should be near -5.8. The SE of the reference (about 0.0006) is small against that
of the chains (about 0.003).

- **abs(z) < 3:** the offset is not confirmed; the first result is read as chance, and both are reported.
- **z <= -3:** the offset is real. The next steps are the same chains with the code of f507e1b, then one move at a time.
- **z >= 3:** neither run can be trusted as it stands; the between-chain SE is suspect.

The offsets of single branches are reported without a test.

## 4b: result (2026-12-24)

**Pass:** the largest abs(z) of the 30 tests is 1.79 (`data-raw/rung4b-all-free/result.csv`).

| Parameter | z at 0.05, 0.25, 0.5, 0.75, 0.95 |
|---|---|
| lambda | -1.79, -0.87, 0.56, 0.91, 0.57 |
| mu | 0.01, -0.46, -0.61, -1.03, -0.56 |
| psi | -0.40, -0.04, 0.53, 0.31, 0.07 |
| theta | 0.39, -0.20, -0.29, -0.96, -0.58 |
| s | -0.24, 1.16, 0.73, 0.23, -0.14 |
| rate | 0.43, -0.29, -1.05, -0.81, -0.18 |

A shift of 0.003 to 0.010 in the share of samples below a quantile would have reached the limit. This run includes the whole-tree
and joint moves, which 4a leaves out, so it does not settle the offset seen in 4a.

## 4a: follow-up, result (2026-12-24)

**The offset is not confirmed.** Over the 96 new chains it is 0.0001 (SE 0.0031, z = 0.02; `data-raw/rung4a-offset/result.csv`).
By the rule above, the first result is read as chance. That result, a narrow fail, stands beside it.

Computed afterwards, with no rule set in advance:
- In the new chains, the 131 cells of the first test have a largest abs(z) of 2.59 (`cells.csv`, written by
  `data-raw/rung4a-offset-cells.R`).
- Over all 128 chains the offset is -0.004 (SE 0.003, z = -1.5), so a bias of more than about 0.01 in mean log tempo is
  unlikely.
- The two sets of chains differ more than expected (p = 0.006), although they share code, tree and settings.

**Limits.** The chains and the weighted maps share the rates, the slices and the path weights, so 4a tests the local moves
and not an error common to both. The reviewer of this record computed the exact shares by a separate inside-outside pass
in base R, which shares only the rates: the weighted maps agree with it (largest abs(z) 2.24 over the 131 cells), and so do
the 96 new chains (2.06). That script is not committed. Nor are the stored chains, which `rung4a-offset-cells.R` reads.
