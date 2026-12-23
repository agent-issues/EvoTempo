# Rung 5: imbalance, gamma and tempo-scaled branch lengths, pre-registered

Committed and pushed before the run. Part of #5: section 10 of the specification asks for these statistics, and neither
`rung5-validation.R` nor `rung5-paths.R` compares them. (The plan of the latter wrongly left gamma and imbalance out as
fixed by the number of cherries.)

## Design

**Script.** `data-raw/rung5-shape.R [nCore]`. Same set-up as `rung5-paths.R`: K = 26 on [-5, 5], mean-rate model, crown
age 4, three sampled extant tips, two fossils, rho = 0.5, parameters fixed at the rung 5 prior medians.

| Arm | Size | Seeds |
|---|---|---|
| Simulator | 16 x 500 | 63 001-63 016 |
| `TempoMCMC()` without characters | 32 chains x 8000, burn-in 200 | 64 001-64 032 |

**Statistics** (7):
- Colless index of the tree of extant tips and terminal fossils (sampled ancestors are not tips);
- gamma statistic of the tree of extant tips, and its square;
- per tree, the share of branches of positive duration whose tempo-scaled length is at most 0.1, 0.3, 1 and 3.

## Decision rule

z = difference of means / sqrt(SE of the simulations^2 + (SD of the chain means / sqrt(32))^2).

**Pass:** abs(z) < 3.5 for all 7 (family-wise error of at most about 1%). The run is not lengthened or repeated, whatever
the result. The shift that would reach z = 3.5 is reported for each statistic.

## Before registration

- A reviewer's own small run (1182 simulated trees, 2 chains) found no difference in the Colless index or in the node
  age that sets gamma (largest abs(z) 1.09).
- The script was tried on 150 simulated trees and 4 short chains, with other seeds. The first try indexed the branch
  lengths of the chains wrongly, which gave abs(z) up to 31 for the shares; this was corrected, and the largest abs(z)
  was then 1.31. A fifth share, at 10, was dropped, because almost every branch is shorter.
