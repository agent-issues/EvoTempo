# Continuing a chain in `TempoMCMC()` (#48, item 4)

## Need

Chains must survive wall-time limits and node failures.  A run split into
segments, each saved when it ends, must equal the unbroken run draw for draw.

## Design

- Every run returns `checkpoint`, and
  `TempoMCMC(resume = run$checkpoint, nIter = n)` continues it for n iterations.
- The checkpoint has the arguments of the first call.  A resumed call accepts
  only `nIter`, `thin` and `record` beside `resume`; any other argument is an
  error, so that a chain cannot silently change its model, data or priors.
  `thin` persists unless given; `record` does not, as it may hold a connection.
- The `i` given to `record` is the number of samples taken so far, whatever
  `thin` was, so that files named by it are not overwritten.
- `nIter` must be a whole number: a fraction would put all later iterations off
  the thinning interval.
- The package version is stored; another version gives a warning.
  Development builds with the same version number are not told apart.
- It also has the internal state `st`, the tuning (`tuneNames`), the coupled
  chains (`mc3`), the number of iterations done, and `.Random.seed`, which is
  restored, so that `set.seed()` before a resumed call has no effect.
- The iteration number continues, burn-in included: thinning (`j %% thin`) and
  swaps (`i %% swapInterval`) then fall where they would in the unbroken run,
  whatever the length of a segment.
- Burn-in belongs to the first call.  A first call with `nIter = 0` ends with
  it.  A run cannot be split inside its burn-in.
- `acceptance` and `swaps` count the iterations of one call; `burninAcceptance`
  is `NULL` in a resumed call.
- The loop stays in `TempoMCMC()`, and its local variables keep their names:
  the empirical pipelines read them, and restore them in their own way.

## Correctness criteria

1. Segments equal the unbroken run exactly: samples, occupancy, `branchX`,
   records, final state and random number state.  To hold for: moves dropped at
   burn-in, tree and start-age moves, a free Gamma shape, coupled chains, a
   thinning interval and a swap interval that do not divide the segment length,
   both engines, `charPower` and `logPrior`.
2. The same after `saveRDS()` and `readRDS()`, and in another R session.
3. Default arguments: seeded chains identical to those before the change.
