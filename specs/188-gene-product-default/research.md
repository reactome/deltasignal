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
and `lun188` (results `76afc077`), beside the earlier Release 98 top-level build `20261126-2322_d6d026b_top98`
(`stim185` at `27b16759`, `lun178_r98` at `906698aa`). Same case keys and statuses on both axes.

**Lun 2019 (11,051 rows, 11,041 scored): 0 calls and 0 reachability calls differ.** Seven values move by at most
0.0004 (all in R-HSA-8953897), none across a cutoff; converged 10,571 of 11,051 rows in both. The specs/180 report
is therefore unchanged and was not re-run.

**HPN stimulation (363 rows): 8 calls move (2.2%), all UP -> no change, all in Immune System (R-HSA-168256) under
HGF and Serum** (AKT pS473, AKT pT308, c-JUN pS73, c-Raf pS338). The registered expectation was under 1% of
calls, so this axis is above it. Scored with `bench/analysis/184/stim_184.py` (output
`~/deltasignal-catalogs/analysis/188/stim_188.json`):

| | pairs | model calls | right | balanced | model - reach (by condition) |
|---|---|---|---|---|---|
| `stim185` (old build) | 718 | 311 | 78 | 0.4076 | +0.0121 [-0.0116, +0.0358] |
| `stim188` (new build) | 718 | 307 | 76 | 0.4035 | +0.0080 [-0.0175, +0.0337] |

Primary pairs moved: 4 (c-Raf pS338 under HGF in the four lines), 2 fixed / 2 broken. Gate G1 unresolved in both.
The reachability arm of the report does not move (another pathway still reaches those readouts).

**Trace.** In the old network the HGF gene (R-HSA-8948362) was an input of 20 copies of one expression reaction
(R-HSA-6789615) and so made the other genes' proteins: pinning HGF reached 6,491 nodes. With pairing the gene
feeds one copy, which makes HGF (R-HSA-56497); pinning it reaches 8 nodes. The eight calls ran through the cross
product the fix removes: the two right answers lost were right through it, as were the two false alarms removed.
Immune System as built: output edges 49,312 -> 34,129, regulator edges 16,166 -> 14,098.

## Step 4 (2026-12-22/23): the served tables re-derived on the paired build (in progress)

The specs/152 gates, on `20261222-1414_7d43d06_r98gp`. Unlike specs/152, predictions changed (curator +56, korkut
-8 against `20261113-1311_baf608b_r98fix`), so table contents can change, not only their provenance.

- **Parity (g4/): passes, zero differences.** Pins 877 / 877 (root 806, root_cycle 58, none 13); readouts 983
  curator + 272 korkut; rails 24,356 folds, 3,922 railed. `engine_rails.json` is stored gzipped.
- **Leads (H1/H2): identical to the served record.** Arms `arrows98gp_k` and `arrows98gp_w` (`--limit 10`) on
  composites `20261222-arrows98gp-10c-src` (results `f6eebe5f`), scored with `score_148.py` against `r98gp` and
  `r98gp_korkut`: korkut untouched class n = 2,715, balanced 0.3834 vs 0.3333, +0.0501 [+0.0212, +0.0786],
  156 differing answers (37 right / 108 false / 11 inverted); curator untouched 4,687: 6 fixed / 11 broken;
  experimental untouched 20: 0 changed.
- **Confidence (g5/confidence_gp.json): every table cell unchanged** (43 cells; the fit split is tuning, where
  no call moved). Validation: curator held-out accuracy 0.9079 -> 0.9109, ECE 0.0499 -> 0.0454, AUC 0.6075 ->
  0.5984 [0.5144, 0.6726]; experimental unchanged (0.7609, ECE 0.1491). All 56 curator gains are held-out cases.
- Serving package `builds/20261222-r98gp-plus-leads-src` assembled (the 92 pathways plus ten `ctx-arrows_`
  composites; same listing as the served package). Not served.
- **Fold ranges (g5/fold_ranges_gp.json): same arms served (korkut a, decryptM b), 8 of 29 cells shift
  slightly, all korkut.** Fitted with `fit_155.py` on `r98gp_korkut` (`76afc077`) and the decryptM arm `r98gp_dm`
  (`f6eebe5f`; the specs/114 frozen-92 case list with the Release 98 phospho map). korkut pairs 2,177 -> 2,155;
  coverage at the 0.5 / 0.9 shares 0.492 / 0.891 (served table: 0.491 / 0.892); decryptM 2,761 pairs, gates as
  before. Largest cell change: down, railed: n 927 -> 938, 90% range 0.195-1.151 (was 0.195-1.151 to three
  figures).
- **Fragility (g5/fragility_gp.json, g5/fragility_score.txt): gate passes, same fragile pairs.** The registered
  20-variant ensemble plus the canonical run, one replay server at a time at `d2645711` (driver outside the repo;
  every run's env probe reads "variant live, every other rule canonical"). The canonical run reproduces the recorded
  call on 34,825 of 34,825 truth-joined pairs. Curator: robust 0.9092 (n 23,058) vs fragile 0.6250 (n 448), +0.2842
  [+0.1325, +0.4601] (RAF set aside +0.3060); korkut: 0.8260 vs 0.2252 (n 262), +0.6008 [+0.5017, +0.6790];
  experimental +0.1855 [-0.0192, +0.4183], fails as before. Fragile counts and flips per variant equal the served
  record (`specs/157-structural-fragility/runs_278/score_278.txt`); only the robust accuracies move, with the
  calls. Table refit with `fit_157.py` (now taking the build, gate line and version as options; without them it
  reproduces the served table): same 17 cells; the touched no-change class shrinks 725 -> 643 pairs (fragile
  rate 0.153 -> 0.173) and up|gt3 604 -> 549 (0.204 -> 0.224), because the cross-product reach is gone.
- **Leads, case by case.** The composite arms equal the served composites' arms prediction for prediction: korkut
  4,579 rows, curator 6,944, experimental 338, and the specs/153 decryptM arm (`arrows98gp_dm153`, results
  `1f2e15ff`) 658 rows, 0 differences in status, pins or calls. The per-arrow statements in `leads.json` are
  therefore carried over with new provenance only.
- **Scope.** `holdout_report.py` on `r98gp`: curator held-out 19,000 cases in 71 pathways, accuracy 0.8977 ->
  0.9006, macro-F1 0.8687 -> 0.8720 (in release 0.9041 -> 0.9071). Against `r98fix_frozen`: 56 fixed / 0 broken
  (Interferon alpha/beta 48, Interferon gamma 4, NOTCH1 4), none in a tuning pathway. Experimental: 0 of 849
  predictions differ (643 / 849, macro-F1 0.6638).

## Step 5: serving

`src/api/` carries the five tables with the new provenance (`20261222-1414_7d43d06_r98gp`); the three suites that
pin the served build follow. The switch itself (`PATHWAY_CATALOG` to `builds/20261222-r98gp-plus-leads-src`, API
recreated) is done with the merge, on Adam's confirmation, because the loaders refuse a table whose build is not
the one served.
