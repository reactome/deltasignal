# specs/189 results (2026-12-22): the context rules fail the gate; RAF is repaired, PIP3 is not

Arms at `adff3235`, run name `lit189`, results under each build's `results/adff3235/`; scored by
`bench/analysis/189/score_189.py` (the specs/187 comparison functions, plus the sign test, the direction-flip
count and the reproduction check; `~/deltasignal-catalogs/analysis/189/score.json`). The spec named
`score_187.py`; that script hard-codes the specs/187 build names, so the new one imports its functions instead.

## Gate: FAILS (`unperturbed`, primary net -323)

| arm vs `without` | primary net (fixed / broken) | korkut | experimental | curator tuning (reported) | curator held-out (reported) |
|---|---|---|---|---|---|
| all | -411 (4 / 415) | -314 (1 / 315) | -97 (3 / 100) | -233 (0 / 233) | -28 (11 / 39) |
| steady | -367 (3 / 370) | -287 (2 / 289) | -80 (1 / 81) | -145 (0 / 145) | -26 (12 / 38) |
| **unperturbed (primary)** | **-323 (5 / 328)**, sign p 4e-90 | -237 (2 / 239) | -86 (3 / 89) | -239 (0 / 239) | -28 (12 / 40) |
| stated | -192 (5 / 197) | -126 (3 / 129) | -66 (2 / 68) | -183 (0 / 183) | -31 (12 / 43) |

Shuffles not run (net <= 0, as registered).

Per pathway (primary net):

| | all | steady | unperturbed | stated |
|---|---|---|---|---|
| PIP3 | -376 | -367 | -323 | -192 |
| RAF | -35 | 0 | 0 | 0 |
| EGFR | 0 | 0 | 0 | 0 |

With RAF set aside (specs/054) the primary arm is unchanged, since RAF contributes 0 to it.

Newly reached korkut readouts (all become change calls): 267, 267, 217, 134; right: 1, 2, 2, 3.

## Against the expectations

- **`all` reproduces specs/187 on RAF and EGFR: yes**, call for call on every axis (0 differing). PIP3 differs
  (korkut 159 calls, experimental 74, tuning 169), as expected from the rebuilt base; its loss is larger here
  (-376 against -319).
- **RAF's reversed calls restored under `steady`: yes, all of them.** RAF goes from -35 (korkut 0 / 25,
  experimental 0 / 10, tuning 0 / 29) to no changed call on any axis once edges marked feedback or adaptation are
  dropped. Of the 152 korkut calls `all` turns from one direction to the other (141 DOWN to UP; RAF 49, PIP3 92,
  EGFR 11), `steady` restores 111.
- **`unperturbed` fails with a smaller loss: yes, but less smaller than predicted** (21% below `all`; I wrote a
  quarter to a half). It is not better than `steady` everywhere: korkut improves (-287 to -237, 50 fewer newly
  reached readouts), experimental and curator tuning get worse (-80 to -86; -145 to -239).
- **`stated` loses less in rough proportion to edges removed: about so.** It keeps 44% of PIP3's edges and 51% of
  the loss. `unknown` context is not where the damage concentrates.

## Caveats on the counts

- **Rows leave scoring.** The abundance rule reads a protein's starting copy. A literature edge into that copy
  makes it a produced copy, so the readout has none left: PIP3 korkut rows with status `no_copy` are 0 in
  `without`, 228 in `unperturbed`, 57 in `stated`. Those rows are in neither column of any pair, so every net
  above is over the rows both arms still score (korkut 1,335 for the first three arms, 1,494 for `stated`).
- **`stated` does not converge well.** Converged solves: curator 53 of 70, experimental 29 of 46, korkut 113 of
  130 (323 korkut rows); the other arms miss at most one solve per axis. Its numbers are partly the iteration
  cap's. The arm took 100 minutes against about 15.
- EGFR's only movement is curator held-out, about 27 newly reached readouts, all called change, 1 right. By the
  2026-11-20 rule that is uninformative rather than harm; the readouts it already reached are 11 fixed / 18
  broken under the primary arm.

## Trace: what is left in PIP3 is not context

Of the 239 korkut calls `unperturbed` breaks (own markers excluded), **184 are total-protein readouts the curated
network leaves at exactly no change**: caspase-9, p21, p53 and TSC2, mostly under the AKT inhibitor and its
pairs. The model reads them at the rails (AKT inhibitor alone: TSC2 100x, p21 100x, p53 100x, caspase-9 10x;
measured: no change). The other 55 are phospho readouts (SRC pY416, AKT pS473 / pT308, GSK3 sites).

Cause, from the build: **590 of the 1,594 kept PIP3 edges land on a protein's curated starting copy, and 433 of
those are activation or inhibition statements** (57 are expression). The sentences behind the four readouts are
about activity: "Akt-mediated ... phosphorylation and inhibition of TSC2", "Akt ... directly downregulate
pro-apoptotic proteins, such as Bad and caspase-9", "MDM2 binds to the tumor suppressor p53 ... and induces its
degradation". An inhibition of a protein's activity is attached as a regulator of the copy our total-protein
readout reads as amount (specs/134), so inhibiting AKT raises the amount of everything AKT inactivates.

That is a mismatch in what an edge's target means, not in cell context, and no context rule can remove it. A
rule for it (activity statements do not regulate amount; only expression and stability statements do) is
suggested by these results, so by the registration it is **not** run here: it would be a new registration scored
on other pathways.

## What stands

- Dropping edges the source marks feedback or adaptation is a real repair: it removes every RAF loss.
- Stated context (treatment, where seen) does not make the remaining edges usable. The gate fails at every level
  of strictness, and on readouts the curated network already answers the edges break calls and fix almost none
  (primary arm: korkut 0 fixed / 28 broken, experimental 3 / 89, curator tuning 0 / 239).
- Matching korkut's own cells stays unscorable: 19 edges name melanoma.

## Presence calls (the delivery's second part), read against their stated reasons

- Intrinsic apoptosis (42 non-constitutive rows): the only call usable as absent at rest is p14-ARF (CDKN2A),
  which the curation list already holds from the TP53 pass. BAX is called inducible from one sentence, but BAX
  protein is present and inactive at rest; TP53 and TP73 are what the pathway regulates.
- Mitotic G1 (100 rows): 20 cell-cycle calls, no inducible ones. They are the pathway's own machinery (MCMs,
  cyclins, MYC, SKP2), present in cycling cells, which is the state the pathway describes.
- No row was added to `curation/annotations.tsv`. Usable yield so far: 3 of 282 genes in TP53, none new here.
