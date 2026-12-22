# TreeLikelihood() on long decaying branches (#90)

`data-raw/issue90-long-branch.R` runs at default tolerances (rtol 1e-10, atol 1e-14), against `tight`: the C++ engine at atol 1e-30 (trilobites) or 1e-40 (constructed tree). `long-branch-main.csv` is `main` at dbe85df; `long-branch-fix.csv` is the fix. Columns `cppMinusTight` and `RMinusTight` are in nats. At beta = 0, `fbd` is `FBDTreeLikelihood()`, which `main` could not evaluate at rho = 0 (NaN).

| case | tight | main C++ | main R | fix C++ | fix R | FBD - tight (fix) |
|---|---|---|---|---|---|---|
| trilobite 1 (lambda 3.9, mu 3.87, psi 0.01, stem 2.5) | -577.4926189 | 4.1e-11 | 4.0e-7 | 4.1e-11 | 4.0e-7 | -3.4e-8 |
| trilobite 2 | -631.1174638 | -1.6e-11 | 3.0e-7 | -1.7e-11 | 3.0e-7 | -9.3e-9 |
| trilobite 3 | -588.7464123 | -8.8e-12 | 3.5e-7 | -9.2e-12 | 3.5e-7 | -1.7e-8 |
| trilobite 4 | -714.1587422 | 2.3e-13 | 2.6e-7 | 0 | 2.6e-7 | -6.4e-9 |
| trilobite 5 | -610.2044812 | 7.6e-11 | 2.1e-7 | 3.5e-11 | 2.1e-7 | -3.1e-8 |
| **trilobite 6** (lambda 0.1, mu 0.09, psi 0.3, stem 100) | -809.3894548 | **+10.03** | **+8.94** | 1.3e-10 | 6.6e-7 | -1.1e-8 |
| **constructed, beta 0** | -196.5966347 | **+65.15** | **+67.89** | 6.2e-10 | 4.6e-7 | -5.0e-9 |
| **constructed, beta 1** | -160.2751933 | **+30.83** | **+35.15** | 3.2e-9 | 3.4e-7 | |

Notes:
- Trilobite case 6 is the example of #90, run on `main`'s inputs. Its tight value (-809.3894548) and its default-tolerance value on `main` (-799.3556632, C++) matched `empirical/trilobites/cet/smoke-results/fbd-check.csv` as committed before #90 (since refreshed: the default there is now -809.3894548, #163), which ties the tight value to RevBayes `dnFBDP` (residual -1.1e-8). The issue's -777.6039354 (and -768.26 / -766.26 at default tolerances) were measured at 48e6bf7 and could not be reproduced from `main`'s inputs.
- The R engine's remaining 2-7e-7 is lsode's error at rtol 1e-10: it falls tenfold at rtol 1e-11. It is also present on `main` in the cases that were not affected, and it is 1e-9 relative or less.
- The `sec*` columns are single wall-clock timings on a shared, loaded machine and are not comparable between the two files. Repeated timings are in the PR.

## Hymenoptera (`data-raw/issue90-hymenoptera.R`)

This is the case from the 2026-11-11 comment on #90: the reference start tree (113 tips, root 323.8), beta = 0, rho 5e-4, condition "extant", start "root", theta 1/120, s 0.3, default tolerances. Values are TreeLikelihood() - FBDTreeLikelihood() in nats:

| lambda, mu, psi | FBD | main C++ | main R | fix C++ | fix R |
|---|---|---|---|---|---|
| 0.2, 0.15, 0.05 | -1880.732531 | +37.1 | -Inf | 3.0e-8 | 2.2e-6 |
| 0.5, 0.45, 0.05 | -2401.652506 | +142 | -Inf | 5.0e-8 | 3.7e-6 |
| 1, 0.9, 0.01 | -1793.017548 | +49.4 | -Inf | 4.1e-8 | 2.2e-6 |

## Stiff regime (#59; not tuned)

Fixture: `stiffTree`/`stiffModel` of `tests/testthat/test-Paths.R` (K = 16, z in [-3, 3], `location = "bm"`).

| s | main C++ | main R | fix C++ | fix R |
|---|---|---|---|---|
| 8 | -6.526686733 | -6.526686665 | -6.526686774 | -6.526686771 |
| 12 | solver fails | -6.369497573 | solver fails | -6.369491519 |
| 14 | solver fails | -44.028169765 | solver fails | -44.028169765 |

At s = 12, #59 reports -6.369491114 as R's value at rtol 1e-13; the fix moves the default-tolerance R value towards it. The C++ failures are in the E solve, which this fix does not touch.
