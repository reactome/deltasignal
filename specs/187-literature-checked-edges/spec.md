# Feature Specification: the literature source's checked edges on three pathways

**Feature Branch**: `specs/187-literature-checked-edges`
**Created**: 2026-12-17
**Status**: Registered before any arm is run
**Input**: Adam, 2026-12-17: run the literature source's new delivery (its note 029) on the benchmarks.

## Question

Three earlier literature deliveries lost on the primary pool (specs/166, 168, 170, 172). The source now delivers
only edges that passed a per-edge check against their sentences, far fewer of them, labelled by kind (`direct`: one
molecule acts on the other; `indirect`: a stated signed effect through unnamed steps), on three pathways of our
Release 98 catalog: PIP3 activates AKT signaling (R-HSA-1257604), RAF/MAP kinase cascade (R-HSA-5673001) and
Signaling by EGFR (R-HSA-177929). Do the checked edges improve the primary pool against the curated network?

The source's own figures (its review, not ours): 87% of sampled edges right, 82% right with the right kind. These
three pathways were used to tune its check; a fourth pathway is its held-out test and is not part of this spec.

## What is already known (checked before registering)

- **Builds** (`bench/analysis/187/build_187.py`, under `~/deltasignal-catalogs/builds/`): `20261217-lit-029-with`
  is the delivery byte for byte; `-without` is the delivery with every row of `literature_origin.csv` removed from
  the network and the nodes only those rows touch removed from the node tables; `-direct` and `-indirect` keep the
  literature rows of one kind. Literature rows: PIP3 1,909 (1,010 direct, 899 indirect), RAF 525 (401, 124), EGFR 539
  (375, 164).
- **The curated base is ours for two pathways and not quite for the third.** Row counts of `-without` against our
  served Release 98 build (`20261120-r98fix-plus-leads-src`; uuids differ, so counts and not rows are compared): RAF
  and EGFR agree on every table (edges, nodes, boundary edges, pools, pool carriers, carrier loops). PIP3 agrees on
  edges (5,486) and differs elsewhere: 4,549 nodes against 4,532, 5,326 boundary edges against 5,318, 5 more
  containment rows, and an EMPTY carrier-loop table against 35 rows. So in the delivery's PIP3 the carrier-loop
  rules have nothing to act on, in both arms. The with / without comparison is still like for like; absolute PIP3
  figures are not our record's. A parity arm (`20261217-r98-ours3`, the three pathway folders copied from the served
  build) measures how much that moves.
- **Code**: `src/`, `bench/` and `scripts/` at `origin/main` (`0d1d1c95`), defaults unchanged.

## Arms (run name `lit187`; ONE arm at a time; every arm `--bench DS_SOLVE_TIMEOUT=3600`, and the literature builds
`--bench DS_PIN_CURATED_ROOT=<builds>/20261217-lit-029-without`, the specs/170 pin rule)

| arm | build | role |
|---|---|---|
| control | `20261217-lit-029-without` | base |
| parity | `20261217-r98-ours3` | our own files for the same pathways; reported per pathway, not a gate |
| gate | `20261217-lit-029-with` | the registered gate |
| direct, indirect | `20261217-lit-029-direct`, `-indirect` | described: the source asked about weighting by kind, and the solver has no edge weights, so each kind alone is the nearest measurement |
| noise | control again under run name `lit187b` | the run-to-run figure the source asked for |
| shuffles | `20261217-lit-029-shuf01`-`19` (the specs/166 degree- and sign-preserving rewiring) | only if the gate's net is > 0 |

## The registered gate (the specs/168 gate, unchanged)

The primary pool is korkut (each drug set's own markers excluded) plus MP-BioPath experimental, over the cases both
arms score. net(X) = #(right in X, wrong in control) - #(wrong in X, right in control). The gate PASSES if and only
if net(gate arm) > 0 and it is above every finished shuffle (rank p <= 0.05). Curator results are reported and never
gated, split as the 2026-11-20 rule requires: readouts the curated network already reaches (a harm check) and
readouts only the new edges reach.

**Prediction, written before running.**
- The gate fails with a net between -150 and -10. The check improves which edges are right; it does not change
  what happens on readouts the curated network could not reach, where earlier deliveries' change calls were right
  1.5% of the time on korkut, because most measured readouts do not move.
- PIP3 carries most of the loss (it has most of the edges and the AKT switch of specs/136); EGFR and RAF are each
  within 20 of zero.
- `indirect` alone loses more per edge than `direct` alone: an indirect edge is a shortcut over unnamed steps and
  reaches further.
- The control repeated gives identical classes (the solver is deterministic on one build); the noise that matters
  is the rebuild noise on record, not run-to-run.
- Parity: RAF and EGFR identical to our build; PIP3 differs.

## Reported back to the source (verdicts and counts only; no pipeline detail enters this repository)

Per pathway and dataset: right with and without, fixed / broken / net, coverage gained, change-call precision on
newly reached readouts; the noise figure; for each lost primary case, the literature `edge_key`s on its route
(`bench/analysis/187/`, added before that step is run); and the largest literature-only network this solver
handles, measured on their sizes if they send one.

## Requirements

- **FR-001:** this file, the build script, the scheduler and the scorer are committed and pushed before any arm runs.
- **FR-002:** a refusal by a bench guard is recorded as such and the arm re-run only with the override the guard
  names, the override recorded in the results.
- **FR-003:** korkut2015 and MP-BioPath experimental are FIT; curator held-out is SELECT and is reported only.
