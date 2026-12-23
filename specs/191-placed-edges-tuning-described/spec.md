# specs/191: the placed literature edges on the three tuning pathways, described (no gate)

**Why.** specs/190 scored the placed literature edges once on a held-out pathway: no call changed. The source has
now delivered the same placement for the three pathways specs/187 and specs/189 used (PIP3/AKT, RAF/MAP kinase,
EGFR), with two repairs made since: a participant grounded as a complex attaches to a complex node, and a
reaction from a form to itself is left out (the defect specs/190 found). These pathways are spent for these
edges, so **nothing here is a gate or a test**. The arms describe one thing: what the placement does to the loss
specs/189 traced on PIP3, where 184 broken korkut calls were total-protein readouts driven through starting
copies by activity statements.

Verdicts only in this repo (Adam, 2026-11-23). The delivery's own figures, the rows each arm keeps and the
structure counted before scoring are in a private registration file written at the same time
(sha256 `ea48f7bbaafb78c43cdce5cb0ff80d9f8140ccacf75fc697ed41a77b53c1b543`).

## Arms (as specs/190; `bench/analysis/191/build_191.py`)

| Arm | Literature rows kept |
|---|---|
| `without` | none (the curated base) |
| `placed` | the delivery as given |
| `placed_steady` | not marked feedback or adaptation |
| `activity_only` | `placed_steady`, minus amount statements kept on a starting copy |

## Protocol (as specs/189)

- Arms run one at a time through `scripts/run_arm.sh` (`bench/analysis/191/sched_191.sh`, run name `lit191`),
  curated-root pins from the `without` build. Axes: curator, experimental, korkut (a drug set's own markers
  excluded).
- Reported per arm, pooled and per pathway: fixed / broken / net on each axis, newly reached readouts and their
  change calls, korkut rows by status, and the korkut calls broken split by readout kind (total protein or
  phospho site) (`bench/analysis/191/score_191.py`).
- Checked before the curated base is used: the delivery minus its literature rows is the same curated network as
  the specs/189 `without` build (it is, row for row), and the `without` run is compared call for call with that
  run.
- No rule is chosen or tuned from these numbers. A rule they suggest needs its own registration on a pathway
  neither side has used.

## Expectations, written before the arms

- `without` reproduces the specs/189 `without` run on every call.
- PIP3: far fewer total-protein breaks than the 184 of specs/189. What is left comes through the amount
  statements kept on starting copies, so `activity_only` breaks fewer total readouts than `placed_steady`
  (my guess: under 60 for `placed_steady`, under 20 for `activity_only`).
- PIP3's phospho breaks (55 in specs/189) stay or grow: activity statements now land on the modified forms the
  phospho readouts read, and some of those forms have no curated producer.
- RAF: `placed_steady` close to 0, `placed` negative through the edges marked feedback or adaptation, as in
  specs/189.
- EGFR: little movement on korkut and experimental.
- Pooled primary net for `placed_steady` between about -120 and 0. A positive net would be checked for a defect
  before it is believed, and would still decide nothing here.
