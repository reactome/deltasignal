# specs/188 results

## Step 1 (2026-12-22): the benchmark build from generator main reproduces the measured build exactly

Build `20261222-1414_7d43d06_r98gp` (generator main `7d43d06`, LNG #133; 92 pathways, 208,793 nodes, 476,179
edges, the same counts as the branch build `20261222-1130_8f28d1a_gp92`). Arms `r98gp` (curator, experimental;
results `a84bacb1`) and `r98gp_korkut` (`76afc077`); both commits carry the solver of main `0d1d1c95` unchanged
(only `bench/analysis/187`, `189` differ).

| axis | rows | scored | right | calls differing from `gp92` | values differing |
|---|---|---|---|---|---|
| curator | 24,100 | 23,511 valid | 21,249 | 0 | 0 |
| experimental | 849 | 845 valid | 643 | 0 | 0 |
| korkut | 11,626 | 10,469 | 8,490 | 0 | 0 |

As expected: the pairing by default builds the networks the specs/186 measurement used.

## Step 3 (2026-12-22): source pathways and lead composites rebuilt

Source build `20261222-1501_7d43d06_r98srcgp` (33 pathways, complete). Composites
`20261222-arrows98gp-10c-src` from `bench/context_build.py` at `adff3235` with the specs/150 r3 inputs
(`arrows_98.tsv`, `centres_98.tsv`, `arrow_members_98.tsv`): 10 centres, 16 arrows bridged, 34 bridges, 0
dangling (each `context_bridge` row checked against the composite's `nodes.csv`); the `context` block (neighbours
and bridge counts per centre) is identical to the served `20261120-arrows98fix-10c-src`.

## Step 2: top-level build, Lun and HPN re-scores

Build `20261222-1511_7d43d06_top98gp` (28 pathways, 859,605 nodes, 1,807,298 edges, complete). Arms `stim188`
and `lun188` running; results to follow.
