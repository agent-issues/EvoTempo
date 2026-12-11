# Plan: a centred log-tempo grid, `grid = "x"` (#146, steps 1-2)

Issue #146: at γ = 1 the characters pin the log-tempo x on every branch, and the default grid stores paths in
standardised units z (x = s z − s²/2), so `s` can move only if every path moves with it. This plan adds a model option
that puts the grid on x itself. The default (`grid = "z"`) is unchanged, bit for bit.

## The model option

`DCETModel(grid = c("z", "x"), xRange = NULL, cover = 5, ...)`.

- `"z"` (default): as now. `nBin` bins on `zRange`, x_k = s z_k − s²/2 (`"mean"`) or s z_k (`"bm"`).
- `"x"`: `nBin` fixed bin centres x_k = seq(xRange[1], xRange[2], length.out = nBin), spacing Δx, the same for every s.
  `zRange` is ignored. `xRange` is required.
- `cover`: under `"x"`, a parameter point is admissible only if the window holds the law that the z-grid is centred on
  to ± `cover` sd: in z units (below), z_1 ≤ −cover and z_K ≥ cover. That law is N(−s²/2, s²) under `"mean"` (the
  lineage-stationary law) and N(0, s²) under `"bm"` (the OU block's law, as for the z-grid). Outside, `.Setup()`
  signals `infeasibleProposal`: every MCMC move rejects it (as for the central scheme's positivity bound), and a direct
  call (`TreeLikelihood()`) is an error. The default 5 matches the default z-window [−5, 5]. Under `"mean"`, with
  c = `cover`, the lower edge needs s ≤ −c + √(c² − 2x_1), and the upper edge s ≤ c − √(c² − 2x_K) (or s ≥
  c + √(c² − 2x_K), in practice excluded by the lower edge; no bound when x_K > c²/2). For the issue's Hymenoptera
  window x ∈ [−16, 10] at c = 5 this admits 0 < s ≤ 2.55. The code checks the condition directly.

The spacing in z, h = Δx/s, grows as s falls. It is not enforced; the issue's guidance (h ≤ 0.2 over the s range
that matters) is a rule for choosing `xRange` and `nBin`, to be reported with the window adequacy in the pipelines.

## The generator on the fixed x-grid: a change of variable

The existing code builds Q from the z-coordinates of the bins: `.OUBlock(z, h, θ, scheme, ζ) · diag(e^{αx})` with drift
centre ζ = αs (`"mean"`) or 0 (`"bm"`). Under `"x"` the grid object carries the same fields, computed from x:

  z_k = (x_k + s²/2)/s (`"mean"`), z_k = x_k/s (`"bm"`);  h = Δx/s.

Nothing downstream changes: `TempoGenerator()`, `.OUBlock()`, `BinRates()`, `.RootPrior()` read (z, h, x, s,
location) from the grid as before. Written in x, the SqRA rates are

  Q_{k,k±1} = θ s²/Δx² · exp(−[(x_{k±1} − m)² − (x_k − m)²]/(4s²)) · e^{αx_k},  m = (α − ½)s² (`"mean"`), 0 (`"bm"`),

the SqRA of the OU block with stationary law N(m, s²), time-changed by e^{αx}; detailed balance gives the
stationary law π_k ∝ N(x_k; m − αs², s²), i.e. N(−s²/2, s²) under `"mean"` (N(−αs², s²) under `"bm"`), exactly on the
grid. The central and upwind schemes take the same (z, h, ζ) and keep their positivity check (central), now with
h = Δx/s.

**Equivalence with the z-grid (the main test).** Fix s, and take the z-grid (K, [a, b]). Its x-image is
x_k = s z_k − s²/2 with spacing Δx = s h. An x-grid with K bins on [s a − s²/2, s b − s²/2] has the same x_k, and
recovers z_k = (x_k + s²/2)/s and h = Δx/s, so the same (z, h, ζ, x) enter `.OUBlock()`: identical Q, per-bin rates,
start prior, and so identical `TreeLikelihood()`, `.LogAugmented()` and character lengths, to round-off (the x_k are
computed by `seq()` on a different range; relative differences ≈ 1e−15). This holds for every scheme and location.

## What changes, function by function

| Function | Change |
|---|---|
| `TempoGrid()` (`R/Generator.R`) | New argument `xRange = NULL`. When given: x as above, z and h by the change of variable, plus `space = "x"` and `dx`. When `NULL`, the object is exactly as now (no new fields). |
| `DCETModel()` (`R/TreeLikelihood.R`) | Arguments `grid`, `xRange`, `cover`; stores `grid`, and under `"x"` also `xRange`, `cover`. Validates `xRange` (increasing pair) and `cover` (≥ 0). |
| `.Setup()` | The only place the package builds the grid from the model. Under `"x"`: `TempoGrid(nBin, s = s, location = , xRange = )`, then the cover check (`.Infeasible()`). Models without `grid` (saved before this change) are `"z"`. |
| `.Shifted()` (`R/MCMC.R`) | The shift by m bins moves x by d = m·Δx: `grid$dx` under `"x"`; unchanged (m·h·s) under `"z"`, so that the default path is bit-identical. |
| `TempoMCMC()` | `st$charLenAffected`: under `"x"` the character lengths depend on x-paths and `rate` only, so `s` is dropped (only `rate`); under `"z"` unchanged. |

**Caches keyed on s.** `.SetKey()` keys the frozen model on (λ, μ, ψ, θ, s, ages, start age): under `"x"` Q and the
start prior still depend on s, so the key is still right (and needed). `st$augLL` is recomputed whenever the set
changes. `st$charLL` is reused by `Target()` for parameters outside `charLenAffected`: dropping `s` under `"x"` is
the intended saving, and is correct only because x does not depend on s there; `.CacheCheck()` (EVOTEMPO_CACHE_CHECK=1)
recomputes `charLL` from scratch before every move and would catch it if not. After an accepted sweep `TempoMCMC()`
recomputes `charLL` unconditionally (unchanged). The C++ engine receives Q, the per-bin rates and x from R
(`frozen.h`, `.CharacterLengthsCpp()`), and builds no grid itself: no C++ change.

**Not changed.** The z-grid path; `SimulateCET()` and the simulators (they take Q and the grid as arguments);
`TempoMoves()`; MC3. A numeric `rootPrior` still has one weight per bin.

## Tests (`tests/testthat/test-XGrid.R`)

1. `TempoGrid(xRange = )`: x fixed across s; z, h by the change of variable; the SqRA stationary law is
   N(x_k; −s²/2, s²) normalised on the grid.
2. Equivalence with the z-grid's image, both engines, both locations, every scheme: `TreeLikelihood()` (with and
   without a character, root and origin), `.LogAugmented()` of a fixed path draw, and `.CharacterLengths()`.
3. The cover rule: a too-narrow window signals `infeasibleProposal` in `.Setup()` and is an error in
   `TreeLikelihood()`; `DCETModel()` argument checks.
4. `TempoMCMC()` with `grid = "x"`, s free, characters with γ = 1, every move type including `shift` and `joint`,
   under EVOTEMPO_CACHE_CHECK=1 on both engines; seeded chains identical between engines.
5. `charLenAffected` is `"rate"` under `"x"`, `c("rate", "s")` under `"z"`.
6. Default grid unchanged: the existing seeded-chain tests (`test-Engine.R`, `test-Paths.R`, `test-Mc3.R`) still pass,
   and a `"z"` model built with the new arguments at their defaults gives an identical chain.

Steps 3-4 of #146 (rungs, SBC, the Hymenoptera pilot) are not part of this change.
