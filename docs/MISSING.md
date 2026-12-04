# Not included here

The repository holds the configurations, path data, random seeds, code and
run-level results for Scenarios I to IV, the conflict-density experiment, the
PSO conflict-graph experiment, the position-measurement noise test and the
safety analyses in `results/*/Poin1/`. Only the items listed below are absent.

## Optional plotting scripts

Three figures have no script here. The numbers behind all three are in
`results/`, so they can be verified without the script.

| Figure | Data it is drawn from |
|---|---|
| 10 | Paths, `hasil.pathX` and `hasil.pathY` in `Validation_Results_rev.mat`. Conflicting pairs under naive simultaneous dispatch, the nonzero off-diagonal entries of `hasil.NcolPair` in the same file. For the conflict-graph edges, see the note below |
| 25 | `results/scen*/Poin1/F_FSTC_Actual.csv` of the four scenarios |
| 27 | the files in `results/noise/` |

**Conflict-graph edges.** `Validation_Results_rev.mat` stores the size of the
graph, in `cg.nCandidatePairs` and `cg.nAllPairs`, but not the edge list. The
edges are returned at run time as `info.conflictPairs` by
`src/optimizers/gwo_conflictgraph_scheduling_avoidanceV4o3.m`, so re-running a
single GWO-CG run of a scenario reproduces them. The conflicting pairs that the
paper lists in Sections 3.2.1 to 3.2.4 are the naive-dispatch pairs of
`hasil.NcolPair`, not the conflict-graph edges, and the two differ: Scenario I
has 4 of the former and 6 of the latter.

Figures 1, 2 and 4 to 9 are schematics and single-package results that do not
come from this code set.
