# Character power and joint prior in `TempoMCMC()` (#48, items 3 and 8)

## Target

The chain samples

    pi(par) x augmented density(tree, paths | par) x L(characters | tree, paths, par)^w

- `charPower` is w >= 0 (default 1).
- `logPrior` gives log pi(par) for a joint pi; without it, pi is the product
  of the densities in `priors`, as before.

## Character power

- w multiplies the log-likelihood inside `CharLL()`, so every move, and the
  stored `st$charLL`, use the powered value.
- At w = 0, `CharLL()` returns 0 without scoring the characters: 0 x -Inf is
  `NaN`.  They are scored once at the start, so that invalid characters stop
  the run there, and the default moves are those of a chain without characters.
- Coupled chains: level r has power w h_r.  A swap uses (h_a - h_b) times the
  difference of w log L, which is the right ratio without further changes.
- The `charLL` column is log L, not w log L: stepping stones need it, and at
  w = 0 it cannot be recovered.  With w other than 1 it is scored once more per
  sample.

## Joint prior

- With `logPrior`, `priors` is a character vector naming the free parameters.
  A list of functions there is an error, so that no density is silently
  ignored.
- `logPrior(par)` gets the named list of all parameters without the Gamma shape
  `alpha`, whose move does not evaluate it; `charPriors$alpha` stays separate,
  as do `agePriors`.
- It is a density in the natural-scale parameters.  A density in transformed
  parameters must include the Jacobian.
- It enters four places: `.ParameterSweep()`, `.JointSweep()`, `.ShiftMove()`
  (which rescales several parameters at once) and `logPost`.  The Hastings
  ratios do not change.
- `MarginalMCMC()` takes it too, as the reference for `TempoMCMC()`.
- `.JointPriors()` attaches the density to the list as the attribute `joint`.
  Signatures of the internal functions stay as they are, and without `logPrior`
  the two sweeps still call `priors[[p]](x)` themselves: scripts of the
  empirical pipelines rebind or inspect these functions.

## Correctness criteria

1. Default arguments: seeded chains identical to those before the change.
2. w = 0: the same samples as a chain without characters, for equal moves.
3. w = 0.4: the same samples as a chain on a character likelihood that is itself
   multiplied by 0.4, uncoupled and coupled.
4. `logPrior` equal to the sum of the independent log densities: the same
   samples as with `priors`, with `joint` and `shift` moves and non-zero beta
   and gamma, in both samplers.
5. A joint prior in which the parameters are dependent, without data that move
   them (parameters scored on the prior alone): the moments of the parameter
   sweep match those of the prior.
6. The cache self-check passes with a power, coupled and uncoupled.
