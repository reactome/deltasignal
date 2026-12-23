# specs/190 results (2026-12-23): the placed edges change no call on the held-out pathway; gate fails at net 0

Arms at `e837d5c0`, run names `lit190` (korkut) and `lit190_cur` (curator, `--limit 1`), builds
`20261223-lit-035-{without,placed,placed_steady,activity_only}`; scored once with
`bench/analysis/190/score_190.py` (`~/deltasignal-catalogs/analysis/190/score.json`). Every solve converged in
every arm (korkut 50 of 50, curator 14 of 14).

## Gate: FAILS (`placed_steady`, net 0: 0 fixed / 0 broken)

| arm vs `without` | korkut (primary) | newly reached korkut readouts | curator held-out (reported) |
|---|---|---|---|
| placed | 0 (0 / 0) | 0 | 0 (0 / 0) |
| **placed_steady (primary)** | **0 (0 / 0)**, sign p 1 | 0 | 0 (0 / 0) |
| activity_only | 0 (0 / 0) | 0 | 0 (0 / 0) |

Shuffles not run (net <= 0, as registered). The three arms give the same calls on every row.

The edges are not inert, they are below the cutoffs: 80 korkut values move, all AKT pS473 / pT308 (a second
route to phospho-AKT lifts it off zero under the AKT and upstream inhibitors; every one stays a DOWN call), and
31 of 98 curator values move, none across a cutoff.

**Rows leaving scoring: 50, all one readout.** Total HSP27 is scored in `without` (564 scored rows) and has no
copy to read in all three arms (514). Traced: one literature reaction is written with phospho-HSPB1
(R-HSA-5218697) as both its input and its output. That is a statement moved onto the phosphorylated form
with nothing else attached, and it makes the form a product of itself. It is the only such reaction of 106.
The rows are in neither column of any pair.

## Against the expectations

- Far less movement than PIP3: yes, none at call level.
- The specs/189 failure mode (total-protein readouts at the rails through starting copies) is absent: yes. No
  total-protein call moves, in `placed_steady` or with the amount statements removed.
- Gate fails or unresolved, net between about -40 and +5: yes, at exactly 0.
- Fewer than 20 rows leaving scoring: **no, 50** (one readout under all 50 drug sets, the self-loop above).
- `placed` and `placed_steady` differ in few or no calls: none.
- Newly reached readouts mostly called change and mostly wrong: not tested, none is newly reached.

## Why nothing moves (structure of the delivery as built, no score involved)

Of the 441 literature edges, 213 lead from a curated node out to a literature-only node and 161 run between
literature-only nodes. 67 end on a curated node: 19 outputs of 9 literature reactions, 38 regulator edges whose
source is a literature-only node, and 10 between two curated nodes. Most of the layer hangs off the curated
network and does not come back, so a pinned drug target has almost no new path to a curated readout.

## What stands

- **Placement removes the harm.** For the first time a literature delivery breaks no curated answer on any axis:
  korkut 0 broken, curator 0 broken (specs/187: -354; specs/189: -323 on the primary pool).
- **It adds no measurable signal on this pathway.** No readout is newly reached and no call is fixed. The source
  built this delivery from part of the literature only, so more edges may follow; this result cannot say whether
  they would help.
- One pathway, 50 drug sets, one cell line. A null here is weak evidence either way.
- A format defect for the source: a moved statement must not be written as a reaction from a form to itself.

## Tooling changes made after registration (no arm, gate or expectation changed)

The first two launches were refused before any case was scored. The bench's cycle-balance guard ("no solve used
a pool") did not skip partial runs as its neighbours do, and this pathway has no interconversion pool; it now
does. `run_arm.sh` refuses `--limit` on a drug axis, so each arm is two runs (korkut in full, curator partial).
