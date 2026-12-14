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
- Trilobite case 6 is the example of #90. The issue's numbers (-777.6039354 tight, -768.26 / -766.26 at default tolerances) were measured on the start tree and age convention of 48e6bf7. `main` has since changed those, so the tight value here is -809.3894548 (as `cet` in `empirical/trilobites/cet/smoke-results/fbd-check.csv`).
- The R engine's remaining 2-7e-7 is lsode's error at rtol 1e-10: it falls tenfold at rtol 1e-11. It is also present on `main` in the cases that were not affected, and it is 1e-9 relative or less.
- The `sec*` columns are single wall-clock timings on a shared, loaded machine and are not comparable between the two files. Repeated timings are in the PR.
