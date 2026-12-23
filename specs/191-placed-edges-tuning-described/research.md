# specs/191 results: the placed literature edges on the three tuning pathways (described, no gate)

Runs: `builds/20261223-lit-037-{without,placed,placed_steady,activity_only}/results/473185f6/lit191`, scored once
with `bench/analysis/191/score_191.py` (output kept privately as `analysis/191/score.json`). Every solve converged
in every arm (curator 46 of 46, korkut 130 of 130). Nothing here is a gate: these pathways were already used for
these edges.

## The curated base is the specs/189 base

The delivery minus its literature rows is row for row the specs/189 `without` build, and the `without` run
reproduces that run on every call: 0 of 1,574 korkut, 0 of 676 curator and 0 of 249 experimental calls differ.

## Against `without` (fixed / broken; korkut with a drug set's own markers excluded)

| Arm | korkut | experimental | primary net | curator tuning | curator held-out |
|---|---|---|---|---|---|
| `placed` | 26 / 220 | 0 / 35 | **-229** | 0 / 93 | 7 / 27 |
| `placed_steady` | 8 / 192 | 0 / 14 | **-198** | 0 / 43 | 6 / 21 |
| `activity_only` | 34 / 6 | 3 / 19 | **+12** (sign p 0.16) | 0 / 76 | 1 / 2 |

Per pathway, primary net: PIP3 -172 / -175 / +12; RAF -34 / 0 / 0; EGFR -23 / -23 / 0.
No korkut row leaves scoring in any arm (1,703 scored in each): the self-reaction defect of specs/190 is gone.

## What the placement did to the specs/189 loss

**It did not remove the total-protein breaks; it relabelled them.** Under `placed_steady` every broken korkut call
is a total-protein readout: 169 on PIP3 (p21 45, TSC2 45, p53 44, EGFRvIII 23, p27 12) and 23 on EGFR
(EGFRvIII). specs/189 counted 184 on PIP3. Three of its four proteins (p21, p53, TSC2) break again, read far from
rest under several drugs (AKT inhibitor alone: p21 100x, p53 and TSC2 62x, p27 10x; measured: no change).

**They now come only through amount statements kept on a starting copy.** Removing those rows (`activity_only`)
leaves no total-protein break at all, on any pathway. The statements behind them are amount statements in the
literature's own words (a kinase "downregulates" p21 and p27; a ligase "induces degradation" of p53), so this is
not a placement error. A single regulator on a starting copy that nothing else feeds reads at full strength: take
the kinase away and the protein rises to the model's ceiling. The cells show no change at the measured time.

**Activity statements moved to modified forms are close to harmless on korkut, and what they change is one
drug.** `activity_only` moves 40 korkut calls, all on PIP3 and all under the SRC inhibitor and its pairs: AKT,
GSK3 and TSC2 phospho sites the curated network calls down (0.17x to 0.25x) are read at about 0.94x, no change.
34 are fixed and 6 broken. specs/138 recorded that this drug did not move its own marker in these cells, so the
gain is the removal of an over-call the record already knew, by diluting SRC's route to AKT, not new signal.
The same dilution costs the gene axes: curator tuning 0 / 76 and experimental 3 / 19, all PIP3, all knockouts
whose DOWN call becomes no change (KIT, BTC, ERBB3, VAV1 and THEM4 over-expression on curator; KIT and ERBB3 on
experimental).

**RAF is repaired by the feedback mark again** (`placed` -34, the other two arms 0 on every axis), as in
specs/189.

**EGFR's korkut loss is one readout** (EGFRvIII total, 23 calls) and goes with the amount statements.

## Expectations against results

| Expectation | Result |
|---|---|
| `without` reproduces specs/189's | met, exactly |
| PIP3 total-protein breaks far fewer than 184 (under 60 for `placed_steady`, under 20 for `activity_only`) | **wrong** for `placed_steady` (169); met for `activity_only` (0) |
| `activity_only` breaks fewer total readouts than `placed_steady` | met |
| PIP3 phospho breaks stay or grow | **wrong**: 0 under `placed_steady`, 6 under `activity_only` (55 in specs/189) |
| RAF: `placed_steady` near 0, `placed` negative | met |
| EGFR: little movement on korkut and experimental | wrong on korkut (-23, one readout) |
| pooled primary net for `placed_steady` between -120 and 0 | **wrong** (-198) |

## What this says

1. The amount / activity split is real and useful as a label: it isolates the whole total-protein loss in one
   class of rows.
2. The remaining problem is strength, not placement. An amount statement is read as the only control of a
   starting copy and moves it to the ceiling. Nothing in these arms tests a fix, and none is chosen here: a rule
   needs its own registration on a pathway neither side has used.
3. Without the amount rows the edges still lower gene-axis accuracy on PIP3 (dilution of receptor knockouts)
   while removing one drug's known over-call. That is not evidence the edges help.

## Run notes

The first launch lost two arms for reasons unrelated to the model: the control started before the database
accepted connections, and `activity_only` was stopped by the host when the machine ran low on memory. Both were
re-run unchanged at the same commit; the unusable folders are kept beside the results
(`lit191_failed_neo4j_down`, `lit191_killed_low_memory`). No score was seen before the re-runs.
