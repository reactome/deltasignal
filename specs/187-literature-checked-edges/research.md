# specs/187 results (2026-12-18): the checked edges fail the gate; the loss is larger than predicted

Arms at `231afb0d`, run name `lit187` (control repeated as `lit187b`), results under each build's
`results/231afb0d/`; scored by `bench/analysis/187/score_187.py` (`~/deltasignal-catalogs/analysis/187/score.json`).
Every solve converges in every arm (curator 70 of 70, experimental 46 of 46, korkut 130 of 130). No bench guard
fired.

## Gate: FAILS (primary net -354)

| arm vs control | primary net | korkut (fixed / broken) | experimental | curator tuning (reported) | curator held-out (reported) |
|---|---|---|---|---|---|
| with (all checked edges) | **-354** | -286 (1 / 287; right 1,082 -> 796 of 1,335) | -68 (1 / 69; 219 -> 151 of 249) | -144 (0 / 144) | -28 (11 / 39) |
| direct only | -112 | -95 (0 / 95) | -17 (1 / 18) | -30 (1 / 31) | -27 (12 / 39) |
| indirect only | -338 | -275 (2 / 277) | -63 (9 / 72) | -197 (11 / 208) | -12 (10 / 22) |

Shuffles not run (net <= 0, as registered).

Per pathway, `with` (primary net; korkut; experimental): PIP3 -319 (-261; -58), RAF -35 (-25; -10), EGFR 0 (0; 0;
its only movement is curator held-out 11 / 39).

Where the loss is:
- **korkut, newly reached readouts.** The edges bring 267 readouts into reach and every one becomes a change call;
  1 of 267 is right. Change calls go from 299 to 585. On readouts the curated network already reached: 0 fixed, 26
  broken.
- **experimental and curator, readouts already reached.** Experimental: 1 newly reached; 1 fixed and 68 broken on
  readouts the curated network already answered. Curator tuning: 0 fixed, 138 broken there. By the 2026-11-20 rule
  that is the harm check, and it fails: the edges flip curated answers.
- korkut losses by readout (call without -> with): PIP3 total EGFR 50 (no change -> UP), caspase-9 39 and 11
  (-> UP, -> DOWN), TSC2 36 and 9, p53 28 and 20 (-> DOWN, -> UP), p21 27 and 23, SRC pY416 27; RAF SRC pY527 19
  (-> UP), MEK pS217 15 and MAPK pT202 10 **from DOWN to UP**, a sign reversal of a correct curated call.

## Against the predictions

- Gate fails: right. Net between -150 and -10: **wrong** (-354).
- PIP3 carries most of the loss: right (-319). RAF and EGFR within 20 of zero: EGFR right (0), **RAF wrong** (-35).
- `indirect` loses more per edge: right (1,187 edges, -338; `direct` 1,786 edges, -112).
- The control repeated gives identical classes: right, on every axis. Run-to-run noise on one build is zero; the
  noise on record is the rebuild noise (identical-content rebuilds).
- Parity with our own build: RAF and EGFR identical on every axis; PIP3 differs on 14 curator-tuning and 10
  experimental cases and no korkut case, the effect of the delivery's empty PIP3 carrier-loop table.

## Lost cases and the edges on their routes

`bench/analysis/187/lost_routes_187.py`: 252 lost curator and experimental cases (the case files carry the pinned
and readout uuids; korkut's do not). 191 have a literature edge on the shortest route from the pinned nodes to the
readout; 81 distinct edge keys; the most frequent is on 39 lost cases, the next on 20, 20, 18, 18. The other 61
have a curated-only shortest route, so their answer changed through a literature edge off that route (a regulator
or a loop). The two tables (per case, per edge key) went back to the source; they are not in this repository.

## Reading

The check made the edges more often right as statements, and that is not what the earlier deliveries failed on. An
edge that is true of some cell reaches a readout that does not move in these cells, and the model calls every
reached readout a change; and a true regulation added to a curated answer changes it. The result is the specs/166
- 172 result again with better edges: reach is not information here. Not adopted.
