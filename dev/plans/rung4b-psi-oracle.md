# Rung 4b, psi: pre-registered rerun of the one-parameter oracle

Committed before the run. Part of #4.

## Why

`data-raw/tempo-location-results/README.md` leaves psi open. Its posterior median came out above the reference in three
comparisons (z = 5.7 in rung 4a(i); 2.73, then 1.46, in the one-parameter oracle of rung 4b), and two of these were
lengthened after a failure. The two oracle runs shared seeds, so they are not independent.

## Design

**Script.** `data-raw/rung4b-psi-oracle.R [nCore]`.

- **Tree, model, truth:** the rung 4b fixture (`data-raw/rung5-results/rung4b.rds`; 10 tips, K = 11 on [-2, 2]) with
  `location = "mean"` and the SqRA scheme, as in the earlier runs. All parameters but psi are fixed at the truth.
- **Exact posterior:** `TreeLikelihood()` times the prior at 401 points of log psi, over 5 prior SDs either side of the
  prior median; trapezoid rule. The same with every second point measures the grid's error.
- **Chains:** `TempoMCMC()` with `tree = 1, node = 2, tip = 2, branch = 2`, `nSlice = 20`, from the truth; the first 200
  iterations are dropped.

| Arm | Chains x iterations | Seeds |
|---|---|---|
| With the character | 64 x 20 000 | 51 001-51 064 |
| Without it | 32 x 20 000 | 52 001-52 032 |

The first arm has 13 times the iterations of the last run, so an offset of the size seen there (0.4% of psi at the
median) should give z of about 5.

## Statistics and decision rule

For each arm and each p in 0.05, 0.25, 0.5, 0.75, 0.95: the fraction of samples at or below the exact p-quantile, minus
p; its SE is the SD of the chains' fractions over the square root of their number.

- **Pass:** abs(z) < 3 in all 10 tests (family-wise error of at most about 4%, by Bonferroni with the t distribution).
- **Fail in the first arm only:** the character likelihood or its use in the psi update is suspect.
- **Fail in both:** the psi update or the path moves are suspect.

The run is not lengthened or repeated, whatever the result. The offset of the median is reported with its 95% interval
either way.

## Changes after registration

- **2026-12-23.** The first run was cut off part-way, when the session that ran it ended. It had saved and shown nothing. The script now
  keeps each finished chain, and the run starts again with the same design, seeds and rule.
- **2026-12-23.** For the last part of the run a second process took chains from the end of the list, with the same
  code and seeds. After the result was known, the script gained the offset of the median, which the rule above asks for.

## Result

**Pass:** the largest abs(z) of the 10 tests is 2.40 (`data-raw/rung4b-psi-results/result.csv`).

| Arm | z at 0.05, 0.25, 0.5, 0.75, 0.95 | Offset of the median of log psi (95% interval) |
|---|---|---|
| With the character | 0.34, 2.40, 1.70, 1.59, 1.97 | -0.0018 (-0.0039, 0.0003) |
| Without it | -0.87, -0.30, 2.17, 1.12, -0.98 | -0.0025 (-0.0048, -0.0002) |

A positive z means too many samples below the exact quantile, so psi too low: the opposite of the three earlier
comparisons. All z of the first arm are positive, but the tests within an arm are correlated. Without the character,
the interval of the median just excludes zero, which is unremarkable among 10 tests. Any bias of the median is
below 0.5%.

**Limits**, from the review of this record:
- The two medians together are 0.21% low, z = -2.7 (computed after the result was known).
- The SE was larger than forecast: an offset of 0.4% would have given z of about 3.8, not 5.
- The exact posteriors with and without the character almost coincide. A chain that ignored the character would have
  expected z between -1.3 and -2.6 and so might have passed. The z observed are not like that, but "fail in the first
  arm only" was a weak test.
- The family-wise error is at most 4.6%, not 4%.
- The plan was committed before the run, but pushed with the results, so only local records show the order.
