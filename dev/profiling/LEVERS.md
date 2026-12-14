# Levers are issues

[Open the profiling tab](https://github.com/agent-issues/EvoTempo/issues?q=label%3Aprofiling) (open and closed). One issue per way to make runs finish sooner, filed from the *Performance lever* template, so no ledger needs upkeep or merge-conflict fixes. Two kinds: time per iteration, and iterations (or search steps) to a good result. A cheap move that is rarely chosen belongs here too: where moves are weighted by gain per second, making one cheaper changes how often it is chosen.

The verdict is the issue's state:
- **open**: live. Claim with `in-progress` and a comment naming the branch.
- **closed, completed**: shipped.
- **closed, not planned**: refuted. *Reopen if* must say what measurement would make it worth retrying.

`bash dev/profiling/digest.sh StratoBayes/StratoBayes-R-package agent-issues/MkPrime agent-issues/TreeSearch agent-issues/EvoTempo` renders every lever across the sibling packages as one table, so a lesson in one sits beside its analogue in another.

## Refresh
When the code has moved a lot (a release, or a merged change to a hot path), not on a timer:
1. Rerun the profiling drivers on the reference host and commit the share-per-phase report in `dev/profiling/` (`baselines.md`).
2. Read every `profiling` issue, open and closed. Reopen refuted levers whose *Reopen if* now holds or whose premise the new report breaks; say why in a comment. Close live ones the report has made moot.
3. Note what was reopened in `dev/profiling/log.md`.

Across runs, quote shares, not absolutes: within one host, shares move by under 1 pp while absolutes can swing ±20%.
