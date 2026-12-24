# Recording the state of each sample in `TempoMCMC()` (#48, item 1)

## Need

With tree moves, `samples` has summaries of each tree only.  Clade, age and
sampled-ancestor summaries need the trees; bridge sampling needs the states.

## Design

- `record = function(state, i)` is called at every stored sample; its values are
  returned in the list `records`.  A callback serves both uses: keep a tree in
  memory, or append to a file, so that a run that is stopped loses nothing.
- `state` has only `tree`, `par`, `paths` and `bin`.  The rest of the internal
  state is derived from these and from the model, and may change.
- The random number stream, the engine option and the chain's handle on its
  characters are kept from the function, so that recording does not alter a
  chain.  The handle matters: `MkLikelihood()` inside a run would otherwise
  score the chain's characters whatever it is given, or replace them.
- With coupled chains the cold state is recorded, as in `samples`.
- `TempoPhylo()` converts the internal tree to `phylo`: tips keep their numbers,
  and internal nodes are renumbered from the root, as other packages expect.
  Attributes `tipType` and `nodeTime` allow an exact way back, and `node` links
  the new numbers to those of `paths` and `bin`.
- Without `record`, the result has no new element.

Continuing a chain (item 4) needs the tuning and the random number state as well
and is a separate change.

## Correctness criteria

1. A chain with `record`, even one that draws random numbers, scores other
   characters or changes the engine, has the same samples and leaves the same
   random number state as one without.
2. The recorded parameters, root bin and tree statistics are those of the same
   row of `samples`, uncoupled and coupled; the last record is the final state.
3. The augmented density of a recorded state, computed afresh, with the
   character likelihood and the priors, gives `logPost`.
4. `TempoTree(TempoPhylo(tree), present = 0)` has the ages, tip types, stem and
   FBD likelihood of `tree`, for trees after moves, with an origin and with
   sampled ancestors.
