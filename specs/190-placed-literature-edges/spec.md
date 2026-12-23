# specs/190: literature edges placed by what they act on, scored once on a held-out pathway

**Why.** specs/189 traced what was left of the literature edges' loss on PIP3 to what an edge's target means, not
to cell context: a statement about a protein's *activity* was attached to its starting copy, which the
total-protein readout reads as *amount* (specs/134). That result suggested a rule, and by the specs/189
registration it could not be scored on those three pathways. The source has now delivered one further pathway,
Signaling by VEGF (R-HSA-194138), with each edge labelled amount or activity, activity statements attached to a
modified form or left out, and the feedback/adaptation mark kept. Neither side has used this pathway for these
edges. This spec registers the rule before any score on it.

Verdicts only in this repo (Adam, 2026-11-23). The delivery's own figures, the rows each arm keeps and the
structure counted before scoring are in a private registration file written at the same time
(sha256 `1f8688be2c4df51cf553025658809308e9ff4535a336f571e0e4b25f2db2cd8f`).

## The arms (registered before scoring; `bench/analysis/190/build_190.py`)

| Arm | Literature rows kept |
|---|---|
| `without` | none (the curated base) |
| `placed` | the delivery as given (the control for the rules) |
| `placed_steady` (**primary**) | not marked feedback or adaptation |
| `activity_only` | `placed_steady`, minus amount statements kept on a starting copy |

The primary arm is the rule specs/189 named: activity statements off starting copies (the source's placement)
plus the one repair specs/189 measured (the feedback/adaptation mark). The treatment and location rules of
specs/189 are not arms here: they failed at every strictness.

One structural caveat, noted now so it is not found later as an excuse: some activity statements land on a
modified form that has no producer in the curated network. Such a form is still a starting copy to the
abundance rule.

## Protocol (as specs/187 and specs/189)

- Arms run one at a time through `scripts/run_arm.sh` (`bench/analysis/190/sched_190.sh`, run name `lit190`),
  curated-root pins from the `without` build. Axes: curator and korkut. The pathway has no MP-BioPath
  experimental case, so the primary pool is korkut alone, with a drug set's own markers excluded.
- **Gate, on `placed_steady`:** net (fixed - broken) on korkut > 0 by an exact sign test at p < 0.05, and above
  degree-preserving shuffles of the kept edges. Shuffles are run only if net > 0.
- Curator is reported, never gated (the pathway is held-out curator): readouts the base already reaches are a
  harm check; newly reached ones are uninformative (Adam, 2026-11-20).
- Reported beside the gate: korkut rows by status per arm (rows that leave scoring because their starting copy
  is now fed), converged solves, newly reached readouts and how many of their change calls are right.
- Scored once. No rule is tuned on the result. `placed` and `activity_only` are reported under the same counts.

## Expectations, written before the arms

- Far less movement than PIP3: fewer edges, most of them ending on nodes only the literature adds, which matter
  only as part of a path back into the curated network.
- The specs/189 failure mode (total-protein readouts sent to the rails through starting copies) should be mostly
  absent. If it reappears I expect it through the amount statements, and `activity_only` to show it by losing
  less than `placed_steady`.
- I expect the gate to **fail or be unresolved**: net between about -40 and +5, with newly reached readouts
  mostly called change and mostly wrong, as on every earlier delivery. Fewer than 20 rows leaving scoring.
- `placed` and `placed_steady` should differ in few or no calls.
- A pass would surprise me and would be checked for a defect before it is believed.
