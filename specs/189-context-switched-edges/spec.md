# specs/189: literature edges switched on by their stated context

**Why.** specs/187 scored the literature source's checked edges on PIP3, RAF and EGFR and they failed (primary net
-354). The lost cases traced to edges that are true but tied to a context: drug resistance, DNA damage, feedback under
an inhibitor. The source has now labelled every piece of evidence behind every edge with what the paper names (cell
line, cell type, tissue, system, treatment, genetic background, dynamics) and marked each edge's dynamics. This spec
registers, before any scoring, how an edge is switched on from those labels. Verdicts only in this repo; the
pipeline's own detail stays private (Adam, 2026-11-23).

**Delivery.** The source's note 033 (2026-12-21): the same checked edges as specs/187 (PIP3 1,909, RAF 525, EGFR 539)
plus the context table. The PIP3 base was rebuilt and now has 35 carrier loops, as ours does. Their blind review:
stated labels 93% right, `unknown` labels 96% right; treatment is the weakest field.

## The rules (registered before scoring; `bench/analysis/189/build_189.py`)

Our benchmark cells are unstressed and untreated except by the benchmark's own perturbation. So an edge is kept
when the literature saw it in such a state.

| Arm | An edge is kept when |
|---|---|
| `all` | always (the delivery as given; the control for the rules) |
| `steady` | the edge is not marked `feedback` or `adaptation` |
| `unperturbed` (**primary**) | `steady`, and at least one paper's evidence for it names no drug, stress or other treatment (treatment `none`, `unknown` or `ligand`) and is not itself feedback or adaptation |
| `stated` | `unperturbed`, and that paper also says where it was seen (a cell line, cell type, tissue or system other than `unknown`) |
| `without` | never (the curated base) |

A ligand counts as unperturbed: it is the pathway's engaged state, and the stimulation benchmark applies ligands.
`unknown` counts as unperturbed in the primary rule, because most evidence names no treatment; `stated` is the
arm that asks whether `unknown` hides the damage.

Edges kept, counted before any score (structure only):

| | all | steady | unperturbed | stated |
|---|---|---|---|---|
| PIP3 | 1,909 | 1,773 | 1,594 | 839 |
| RAF | 525 | 446 | 404 | 174 |
| EGFR | 539 | 484 | 421 | 235 |

**Not an arm: matching the dataset's own cells.** korkut is SK-Mel-133 (melanoma). 19 edges in all have evidence
naming melanoma (PIP3 5, RAF 14, EGFR 0), too few to score. Reported as a count.

## Protocol (as specs/166-172 and specs/187)

- Arms run one at a time through `scripts/run_arm.sh` (`bench/analysis/189/sched_189.sh`), curated-root pins from
  the `without` build (`DS_PIN_CURATED_ROOT`), curator, experimental and korkut.
- Scored with `bench/analysis/187/score_187.py` against `without`.
- **Primary pool** (FIT axes): korkut with a drug set's own markers excluded, plus MP-BioPath experimental.
- **Gate, on the primary arm `unperturbed`:** net (fixed - broken) on the primary pool > 0 by an exact sign test at
  p < 0.05, and above degree-preserving shuffles of the kept edges. Shuffles are run only if net > 0.
- Curator is reported, never gated: tuning; held-out split into readouts the base already reaches (a harm check)
  and newly reached ones (uninformative).
- RAF is reported with and without (specs/054).
- `steady` and `stated` are reported beside it under the same counts. No rule is tuned on the result; a rule
  suggested by these results would be a new registration scored on other pathways.

## Expectations, written before the arms

- `all` reproduces specs/187 on RAF and EGFR (same edges, same base); PIP3 differs somewhat (the rebuilt base).
- The rules remove 8-22% of edges (`steady`, `unperturbed`) and about 57% (`stated`). specs/187's damage was mostly
  reach: 267 newly reached korkut readouts all called change, 1 right. The primary rule keeps most of that reach, so
  I expect `unperturbed` to **fail** with a smaller loss than `all` (perhaps a quarter to a half smaller), and the
  25 RAF calls that flipped DOWN to UP through ERK -| RAF feedback to be restored under `steady`.
- `stated` loses less again, roughly in proportion to edges removed. If it loses much less than its share of edges,
  `unknown` evidence is where the damage is, which is worth telling the source.
- A pass on `unperturbed` would surprise me and would be checked for a defect before it is believed.
