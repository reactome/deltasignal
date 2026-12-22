# specs/186 research: curated hand-offs the generator drops

Run 2026-11-28, Release 98. Generator branch `curated-handoffs-186`: `9a18289` (changes 1–2), `809b645` (pool naming
fix), `077141d` (amendment 1). Solver and bench at `27fde9b5`. Every axis here is FIT or SELECT.

**State: stage 1 is incomplete.** The structural target is met and the 92-pathway axes are measured. The top-level
axes (Lun, HPN-DREAM stimuli) are not: Signal Transduction no longer solves inside the 10-minute limit.

## Builds

| Build | List | Generator | Flags | Curated edges | Nodes |
|---|---|---|---|---|---|
| `20261128-1350_9a18289_c92_186` | 92 | `9a18289` | off | 252,285 rows | 209,968 rows |
| `20261128-1350_9a18289_a92_186` | 92 | `9a18289` | changes 1–2 | +1 | same |
| `20261128-1642_077141d_a92_186b` | 92 | `077141d` | changes 1–3 | +230 | −943 |
| `20261128-1540_809b645_a28_186b` | 28 | `809b645` | changes 1–2 | | |
| `20261128-1642_077141d_a28_186c` | 28 | `077141d` | changes 1–3 | | |

`20261128-1437_9a18289_a28_186` is incomplete (a pool named by a variant key broke `export_containment` on Signal
Transduction and Immune System; fixed in `809b645`) and is not used.

## S1: curated hand-offs (`handoff_186.py`, top-level build, 12,280 hand-offs)

| | Unconnected | Lost |
|---|---|---|
| current build `20261126-2322_d6d026b_top98` | 54 (26 input, 20 catalyst, 8 regulator) | |
| changes 1–2 | 8 | 0 |
| changes 1–3 | 2 | 0 |

- The 54: GPCR dissociation into Gβγ and Gα:GTP effectors (about 25), ERK (3), mTORC1 (3), coagulation proteases and
  single cases (about 15), small-molecule regulators Ca²⁺, NADH, AMP (8).
- The 8 left after changes 1–2 are six reaction pairs with one cause (a capped producer followed by a capped reaction
  that reads a pool), which amendment 1 fixes.
- The 2 left are one pair, R-HSA-9604834 → R-HSA-9604829 (SIRT6 at the NOTCH genes), not yet traced.
- The test is weak by construction: a hand-off counts as connected when any one copy is joined. 54 is a floor.
- S1 passes.

## Control

`c92` reproduces the recorded Release 98 results (`20261113-1311_baf608b_r98fix`, `r98fix_frozen_h`) exactly: 24,100
curator and 849 experimental cases, no class and no value differs.

## The 92 benchmark pathways

| Axis | Changes 1–2 against control | Changes 1–3 against control |
|---|---|---|
| curator, 24,100 cases | 0 moved | 0 moved |
| experimental, 849 cases | 0 moved | 0 moved |
| korkut, 11,626 rows | 0 rows differ | 114 calls change, all in R-HSA-5673001: 0 fixed, 102 broken, 12 newly scored and wrong |

- Changes 1–2 add one edge to the 92 pathways (Class I MHC). The benchmark pathways are small and hold almost none of
  the dropped hand-offs, so these axes cannot judge the change.
- **Korkut under change 3, traced.** The capped "Dissociation of RAS:RAF complex" (R-HSA-5672980) releases the set
  "RAF/MAPK scaffolds" (R-HSA-5672717). Its variants (integrin:fibronectin:SRC complexes, 18 of them) were starting
  copies, assembled from their proteins by boundary edges and read through `R-HSA-5672717::pool`. Amendment 1 feeds
  them from the release (25 `variant_split` edges), so they stop being roots and 450 boundary `assembly` edges go.
  SRC and fibronectin lose starting copies: total SRC reads 0.05 where it read 1, in every drug set, and a SRC pin
  disappears (144 rows pin fewer nodes). Correct RAF rows fall from 507 to 405 of 600.
- This is the class specs/018 and specs/049 describe: a release joined back to the start of a cycle leaves the
  carrier with no supply of its own. The carrier-loop and twin rules do not see a copy fed by `variant_split`.
- The pairs `_wire_capped_outputs` treats as "following" come from the generator's connectivity table, which under
  `LNG_DIAGRAM_CONNECTIVITY` is wider than Neo4j `precedingEvent`: R-HSA-5672980's `precedingEvent` followers are
  R-HSA-5674366 and R-HSA-5674385 only. Which table entry joins the scaffold release to its reader is not yet traced.
- G1 is read with RAF set aside: 0 on every axis. Raw korkut is −102.

## The top-level pathways: not measured

- Lun (`lun186`) and the HPN stimuli (`stim186`) on `a28_186b` both stopped at Signal Transduction: one solve passed
  the 600 s limit. On the current build the same solves take seconds. A re-run with a 3,000 s limit (`stim186_t`) was
  still inside Signal Transduction when this was written.
- Cause: one cyclic component of 3,927 nodes, where the largest was 958 (nodes in cycles 4,986 → 7,958). It is closed
  by two `variant_split` edges, R-HSA-169289 (p-T,Y MAPKs released by R-HSA-5672980) → p-MAPK3 and p-MAPK1. ERK is a
  curated catalyst or regulator of RAF phosphorylation and of steps in the PDGF, FGFR and ERBB2 branches; while its
  release reached nothing those steps read an unfed copy.
- The loop is curated. It is the RAF/ERK loop of specs/054 at the scale of the whole network. Immune System and
  Hemostasis keep their loop structure.
- The registered predictions (p70S6K called UP, RSK reachable) are untested.

## Uncapping (`uncap_186.py`)

165 reactions are over `LNG_MAX_VARIANTS` = 512 in the top-level build (136 by fallback step 1, 13 by step 2, 16 by
step 3). Fully decomposed, 35 exceed 20,000 copies each (not counted further); the other 130 total about 358,000
copies, against about 190,000 copies in the whole build. Removing or raising the cap does not replace the connection.

## What this leaves open

1. Whether Signal Transduction converges at all with the ERK loop closed, and what it then predicts.
2. A copy fed only by a release that returns it to the start of a cycle needs a supply of its own. Options: keep the
   boundary decomposition for such a copy, or extend the carrier and twin rules to `variant_split`.
3. Which rows of the connectivity table are curated `precedingEvent` and which are diagram-derived.

## Stage 1b (Adam, 2026-11-28): do the curator and experimental cases say the cap handling is right?

Scripts: `uncap_186.py` (which reactions are over the cap, by fallback step), `cap_cases_186.py` (each case's route
against the cap), `cap_table_186.py` (every pooled input). Control build `20261128-1350_9a18289_c92_186`, results
`c92_186`. Post hoc, on SELECT and FIT cases.

- 48 reactions are over the cap in 20 of the 92 pathways: 41 by step 1, 1 by step 2, 6 by step 3. They read 128
  pooled inputs: 79 fed only by made variants, 45 only by starting copies, 4 by both.
- An earlier pass that counted every pool (the specs/102 regulators and pooled depleters too) is not used.

| | Route depends on a capped reaction | A capped reaction on a route | Route avoids them |
|---|---|---|---|
| curator, tuning | 0.794 (446) | 0.644 (388) | 0.856 (2,118) |
| curator, held-out | 0.802 (808) | 0.722 (36) | 0.877 (5,815) |
| experimental | 0.902 (61) | 0.792 (96) | 0.848 (554) |

Per pathway the deficit is concentrated: Interferon gamma 0.75 (300 cases) against 1.00, RUNX1 0.41 (34) against 0.89,
ROBO 0.57 (14) against 0.99, Mitotic G1 0.77 and 0.56 (440) against 0.93. WNT, Interferon α/β, PIP3 and Class I MHC
show none.

### Traced: Interferon gamma, 75 held-out errors from one capped reaction

"Expression of IFNG-stimulated genes" (R-HSA-1031716, a BlackBoxEvent) has one input, the set "IFNG-regulated genes
with GAS promoter elements" (15 members, 74 genes flattened), and 15 outputs (eight protein sets and seven proteins).
Reactome records no pairing of a gene with its protein. The generator binds an output set to an input set by
reference identity, and a gene and its protein have different reference entities, so nothing binds, the copies
multiply past the cap, and step 3 writes ONE copy that reads a pool of all 74 genes and writes all 15 outputs.

- Over-expressing IRF4, HLA-A, PML, B2M or CIITA pins that gene's starting copy in the pool, the pool rises, and every
  product is called UP: 70 false alarms (14 readouts × 5 genes; curators expect no change).
- Knocking one out moves the pool by 1 part in 74, so its own product is called no change: 5 misses.
- The 225 right cases are IFNG, STAT1 and JAK1 perturbations, which act through the regulator and are unaffected.

So the single-copy fallback couples every input member to every output. Uncapped, the same reaction would be a full
cross product of genes and products, which is no better. What is missing is the gene-to-product pairing.

Not yet traced: RUNX1 (pools of 420 nucleosome variants; H3F3A, CBFB, CCND1, RUNX1 called changed where no change is
expected), ROBO (a 384-variant ribosomal pool; RPL10, RPL22, RPL5), Mitotic G1 (catalyst and regulator pools; AKT1,
CDKN1B, CCNE1).

### Traced: the other pathways with a deficit

- **Interferon α/β, 50 held-out errors, the same defect.** "Expression of IFN-induced genes" (R-HSA-1015702): 45
  genes in, 27 outputs. HLA-A and IRF4 over-expression are called UP on every product (48 of their 50 cases), and each
  one's knockout misses its own product (2).
- **RUNX1 (H3F3A) and ROBO (RPL10, RPL22): not the cap.** The pooled complex holds a set of alternatives (histone H3
  has three members; RPL10 has RPL10L, RPL22 has RPL22L1). A pool reads the mean of its variants, so knocking out one
  alternative reads 0.44–0.48 (H3F3A) or moves the readout 1.5× (RPL10), where curators expect no change. Decomposed
  copies would read the same mean; this is how an alternative is combined, the question specs/038 measured.
- **RUNX1 (CBFB, RUNX1, CCND1) and ROBO (RPL5): not the cap.** The pooled inputs there are fed by made variants and
  the perturbed protein is in every variant.
- **Mitotic G1 and WNT: not traced.** G1's errors are led by AKT1, CDKN1B and CCNE1 (the p27 assembly-factor role of
  specs/102); WNT's by WNT5A (31 of 48).

### The gene-to-product defect, sized

It costs 125 curator held-out cases (75 Interferon gamma, 50 Interferon α/β), about 0.7 points of held-out accuracy.
79 human reactions in Release 98 take a set of genes as input: "Expression of …" BlackBoxEvents (genes in, proteins
out) and promoter-binding reactions (genes in, one transcription-factor:gene complex out). A gene references an
ENSEMBL `ReferenceDNASequence`, its protein a UniProt reference; both carry the same primary gene name. The binding in
`bind_output_slots` compares reference entities, so a gene set never binds to its protein set, capped or not: below
the cap the reaction becomes the full cross product (every gene makes every protein), above it one pooled copy.

## Amendment 2: a gene makes its own product (`LNG_GENE_PRODUCT_BINDING`)

Builds `20261128-2005_8100a85_g92_186` (pairing only) and `20261128-2057_0000599_g92_186b` (pairing, and the readout
proxy file lists a producing copy only for the species it writes). Control `c92`. 31 reactions in 15 of the 92
pathways are paired. Results `g92_186`, `g92_186b` and their `_korkut` arms.

| G92b against control | Moved | Fixed | Broken |
|---|---|---|---|
| curator held-out | 56 | 56 | 0 (sign test p 1.4e-17) |
| curator tuning | 0 | | |
| experimental | 0 | | |
| korkut | 10 | 1 | 9 |

- **P1 passes** (56 / 0). **P2 passes**: recall of real changes 0.8311 → 0.8316 (9,190 cases).
- Fixed: Interferon α/β 48 (338 → 386 of 448 right), Interferon gamma 4, NOTCH1 4. The first build fixed 49; the
  proxy file accounts for the other 7. Converged solves unchanged (1,724 of 1,725; 244 of 244).
- I predicted about 125 and fewer than 10 broken. Interferon α/β came in as predicted; Interferon gamma did not.
- **Interferon gamma keeps 70 false alarms, and the cause is curated.** The gene set is also an input of "GAF binds
  the GAS promoter elements in the IFNG-regulated genes" (R-HSA-1031713), whose output, "GAF bound to GAS promoter
  element" (R-HSA-1031710), holds a generic promoter entity (R-ALL-1031708) and not the gene. That complex regulates
  every expression copy, so one gene's over-expression still raises every product (IRF4 on HLA class I: 3.6× before,
  2.1× now). In Interferon α/β the matching complex (R-HSA-1015697) holds the gene set itself, so the pairing carries
  through. A curation-review item, not a generator rule.
- **Korkut, traced.** All ten moved calls are total AKT under the AKT inhibitor in IL-4/IL-13 signalling
  (R-HSA-6785807). The drug's pins include the AKT1 gene of a 12-gene expression set. Before, that lowered all twelve
  products by one twelfth (0.917, no change); now it zeroes AKT1 alone (down; measured no change in 9 of 10). The
  pairing is right for a gene knockout; the loss is the drug being applied as one.

## The Signal Transduction loop and the diagram connections (Adam, 2026-11-28)

Adam: the loop is likely a generator bug; the generator should follow the diagram's edges and `precedingEvent`, which
should almost always agree on the 92 pathways; check that this is what happens. Read from the build logs, the build
files and the local diagram files; no new build.

**1. The top-level builds use no diagram connections at all.** 27 of the 28 top-level pathways log "No diagram (own
or ancestor) covers …": `~/reactome-diagrams/98` holds 108 diagrams (the benchmark pathways), and a top-level diagram
draws its sub-pathways as boxes anyway (`LNG_DIAGRAM_SUBPATHWAYS`, specs/070, is off). Signal Transduction's
connection table is 2,429 `precedingEvent` rows and nothing else. Every result on a top-level build (specs/114, Lun,
the HPN stimuli of specs/184–185, this spec's hand-off audit, and "RAS:GTP is by design") was measured without them.

**2. On the 92 pathways the two sources agree on 73% of drawn pairs.** 82 pathways have drawn pairs: 2,534 in all,
1,845 already a `precedingEvent`, 689 added by the diagram. In 15 pathways every drawn pair is already a
`precedingEvent`. The reverse (a `precedingEvent` the diagram does not draw) is not counted yet.

**3. The loop is closed mostly by a fallback, not by a curated link.** Inside the 3,927-node component
(`a28_186b`), each edge into a reaction, by whether a reaction that makes the source node precedes the reader:

| Role | A producer precedes the reader | Produced, by no preceding reaction | Starting copy |
|---|---|---|---|
| input | 2,064 | 15 | 146 |
| catalyst | 678 | 74 | 0 |
| regulator | 11 | 605 | 0 |

`append_regulators._existing` gives a catalyst or regulator "the copy a curated preceding reaction produces, else
ANY produced copy". 605 of the 616 regulator edges in the loop are that fallback (R-HSA-9653109 and R-HSA-9657583 on
R-HSA-5672978, 240 copies each; p-ERK R-HSA-109844 on R-HSA-173488). It joins a regulator to a copy no curated or
drawn link connects it to, which is the opposite of "its own node unless connected".

**4. The diagram draws regulator links the generator does not read.** `_drawn_pairs` pairs a producer's output glyph
with a consumer's `inputs` and `catalysts` only. The 108 local diagrams also carry 286 `activators` and 219
`inhibitors` entries, which give 205 and 155 further producer → consumer pairs (2,942 are read today). Curators rarely
write a `precedingEvent` for a regulation (11 of 616 here), so a regulator's only connection evidence is the diagram,
and it is ignored.

## Amendment 3 (2026-11-29): diagram regulator links, no fallback, sub-pathway diagrams

Generator `ebec51c` (branch `curated-handoffs-186`). Control `20261128-2057_0000599_g92_186b` (pairing only),
results `d816bb5b/g92_186b[_korkut]`. Paired with `bench/analysis/186/compare_186.py`.

**Invalid builds.** `20261129-0801_ebec51c_d92_186` and `..._f92_186` read the Release 97 diagrams (no
`LNG_DIAGRAM_DIR`). Their arms were stopped before any result. Nothing below uses them.

**Diagram mirror.** `~/reactome-diagrams/98-all`: 2,780 files for the 1,390 human pathways with a diagram, fetched
from Reactome's public download site (current release 98); all parse; the 216 files of the old mirror are identical.

### Do the diagrams and `precedingEvent` agree? (`diagram_agreement_186.py`, 92 pathways)

| | count |
|---|---|
| drawn flow links (output glyph = input or catalyst glyph) | 2,534, of which 1,845 are a `precedingEvent` |
| drawn regulator links (activator or inhibitor glyph) not already a flow link | 318, of which 199 are a `precedingEvent` |
| `precedingEvent` pairs inside a pathway | 4,569 |
| ... drawn | 2,044 |
| ... sharing an entity in the database, not drawn | 1,859, of which 28 have both reactions on the covering diagram |
| ... sharing no entity (an ordering, not a hand-off) | 666 |

Where both reactions are on the diagram, 2,044 of 2,072 curated hand-offs are drawn: they agree, as Adam expected.
The other 1,831 are in pathways whose covering diagram draws no reaction at all, only sub-pathway boxes: 9 of the 92
(R-HSA-73884, 194315, 2559583, 195721, 3700989, 5358351, 5693532, 388841, 73894: base excision repair, RHO GTPases,
senescence, WNT, TP53 transcription, Hedgehog, DSB Repair, co-stimulation, DNA Repair). Those nine have had no
diagram connection in any build so far. 12 pathways agree fully in both directions.

### Structure (`structure_186.py`, logic_network + boundary edges)

| build | nodes | cyclic nodes | largest loop | regulator edges: made / starting copy | catalyst edges: made / starting |
|---|---|---|---|---|---|
| control | 208,793 | 15,379 | 1,263 | 13,270 / 3,976 | 14,020 / 8,413 |
| D92 `20261129-0843_ebec51c_d92_186r` | 208,792 | 15,835 | 1,263 | 13,270 / 3,976 | 14,020 / 8,413 |
| F92 `20261129-0843_ebec51c_f92_186r` | 227,286 | 15,008 | 1,263 | 11,762 / 5,484 | 13,873 / 8,560 |
| S92 `20261129-0843_ebec51c_s92_186` | 201,375 | 21,114 | 1,263 | 12,947 / 4,299 | 13,916 / 8,517 |

On the 92, 1,508 regulator edges and 147 catalyst edges (11% and 1%) rested on the "any produced copy" fallback;
with sub-pathway diagrams 323 and 104 do.

### Cases (fixed / broken against the control; RAF does not move in any arm)

| arm | curator held-out | curator tuning | experimental | korkut |
|---|---|---|---|---|
| D92 | 0 / 0 | 7 / 93 | 7 / 2 | 17 / 0 |
| F92 | 12 / 104 | 23 / 164 | 9 / 13 | 36 / 11 |
| S92 | 26 / 137 | 170 / 735 | 29 / 76 | 66 / 99 |

Accuracy: curator all 21,249 → D92 21,163, F92 21,016, S92 20,573 of 23,511; experimental 643 → 648, 639, 596 of
845; korkut 8,490 → 8,507, 8,515 of 10,469 and 8,469 → 8,436 of 10,448 (S92; 21 cases leave scoring).
Converged solves do not change. Results under each build's `results/3ce2872c/` (`5fa3b220` for the `_expx` runs).

The prediction written before the builds was wrong on D92 (93 curator cases move, not fewer than 50) and roughly
right on F92 in size, wrong in cause.

**Bench guards that fired.** F92 experimental and S92 curator stop with "DS_SELF_INHIBITOR_COPIES=on but no solve
added a copy pair", S92 experimental with "DS_RNA_TWIN=on but no solve added an RNA supply edge". Both solver rules
(specs/095, specs/100) join a transcribed mRNA copy to the copy translation reads. The diagram links now make that
join in the network, so the rules find nothing. Re-run with the rule switched off (`s92_186x`, `s92_186_expx`,
`f92_186r_expx`), which is the same solve.

**D92, traced by perturbation.** Only Mitotic G1 moves. MYC and MAX now reach the cyclin readouts (54 curator cases
where the curators wrote no change, read as a change; the experimental MYC knockout cases move the right way, 3
fixed). ABL1, JAK2, PTK6 and SRC knockouts lose their fall (32). korkut 17 fixed, 0 broken. Not traced to an edge.

**F92, traced to the edges** (regulator slots that lose a made source): complexes a binding reaction makes and that
inhibit another reaction, with no `precedingEvent`: SOST:LRP5/6 and KRM:DKK:LRP5/6 on "WNT binds to FZD and LRP5/6",
FRAT1,2:GSK3beta on three beta-catenin phosphorylations, pT298-NLK dimer on TCF/LEF promoter binding, NLK
mRNA:miR-92b RISC on NLK translation, RUNX2:STAT1 on RUNX2 translocation. These are drawn, but on sub-pathway
diagrams the build does not read (R-HSA-8878166's own diagram has no glyph for RUNX2:STAT1). So without the
sub-pathway diagrams the no-fallback rule cuts real connections; F92 alone is not a fair test of it.

**S92: the connections are more faithful and the solver does not cope.** Loops grow in exactly the nine pathways
(DNA Repair cyclic nodes 887 → 2,496, RHO GTPases 31 → 1,204, senescence 0 → 524, TP53 transcription 74 → 187 with
its largest loop 74 → 144). In TP53 transcription (curator 147 fixed / 556 broken, experimental 21 / 59, korkut
50 / 99):
- the MDM2 that TP53 transcribes is now the MDM2 that degrades TP53 (MDM2 pins 2 → 1), so the TP53-MDM2 negative
  feedback is closed for the first time;
- the median readout is then about 2.04x for AKT1 knockout AND AKT1 over-expression, AKT2 both ways, DAXX
  over-expression, MDM4 knockout; ATM, CHEK2 and BRCA1 knockouts read UP (1.3 to 1.7x) where they read 0.18 to 0.55x;
  MDM2 itself reads exactly 1 both ways. One value for opposite perturbations is a solver artefact on the new loop,
  not a prediction. Which rule produces it is not traced yet.
- WNT's APC and AMER1 knockouts invert in F92 and in S92 (expected UP, read DOWN). Not traced; the release pool
  (specs/086) and the destruction complex as catalyst of the PP2A step (R-HSA-195297 → R-HSA-3601585) are the
  candidates.

**Reading.** Not adopted; nothing is a default. The generator changes do what they were registered to do. The
accuracy fall is where the solver's structural rules (twins, pools, own-product depletion, carrier loops), tuned on
networks without these connections, meet loops that are now closed. That is stage 2 of this spec: re-examine each
rule on the new networks, starting with the TP53-MDM2 loop.

### Benchmark pins on DNA-level entities (`dna_pins_186.py`, control build)

A gene name resolves to every entity whose reference carries it, the gene and its transcript included.

| axis | pinned perturbations | pins | on a protein | on a gene | on a transcript | perturbations with a gene/transcript pin | only such pins |
|---|---|---|---|---|---|---|---|
| curator | 1,705 | 3,855 | 3,673 | 156 | 26 | 166 | 118 |
| experimental | 244 | 880 | 852 | 20 | 8 | 20 | 8 |

Most are in IL-4/IL-13 (36 perturbations), Pre-NOTCH (16), RUNX1 (14), TP53 (12), pluripotency (12), IFN gamma (10).
For a knockout, pinning the gene is right once the gene makes only its own protein (amendment 2). For a drug it is
not: an inhibitor acts on the protein (the AKT inhibitor zeroing the AKT1 gene, 9 korkut cases). Not changed here.

### T28: the top-level build with every change and sub-pathway diagrams (`20261129-0928_ebec51c_t28_186`)

| build | nodes | cyclic nodes | largest loop | regulator edges: made / starting copy |
|---|---|---|---|---|
| `top98` (Release 98 baseline, no diagram links) | 861,009 | 22,534 | 2,386 | 52,077 / 20,267 |
| `a28_186c` (hand-off changes 1-3, no diagram links) | 859,500 | 26,709 | 3,927 | 52,077 / 20,267 |
| T28 | 797,316 | 102,800 | 10,524 | 46,761 / 24,353 |

Largest loop per pathway, top98 → a28_186c → T28: Signal Transduction 958 → 3,927 → 10,524; Immune System 337 →
824 → 1,574; Cell Cycle 745 → 137 → 2,017; Gene expression 2,386 → 2,386 → 4,423; Metabolism 1,161 throughout.

So the Signal Transduction loop is not made by the fallback. With the fallback gone (4,086 more regulator edges on
starting copies) and the drawn connections read, the loop is 2.7 times larger. The 605 fallback edges inside the
3,927-node loop were replaced by drawn links that connect more. The loop is curated and drawn connectivity; what is
missing is a solver that handles it. Lun and the HPN stimuli were not run on T28: Signal Transduction did not solve
in 2 h 50 min at 3,927 nodes, and no solve was attempted at 10,524.

## Amendment 4 (2026-11-29): is every loop in the networks in Reactome? (`loop_provenance_186.py`)

Outputs: `~/deltasignal-catalogs/analysis/186/loops_{g92b,s92,t28}.tsv` (per pathway) and `.none.tsv` (every
unlinked join inside a loop). No build, no solve.

**Edges: yes.** Every reaction edge inside a loop is in Neo4j with that entity (or a set holding it) in that role
and with the regulator's sign: 34,063 of 34,071 on S92, 194,247 of 194,255 on T28. The 8 exceptions are the
specs/102 summation supplement in Mitotic G1 (regulations we added on purpose).

**Joins: mostly, not all.** Cyclic nodes that remain when joins are removed:

| | control g92b | S92 | T28 (top-level) |
|---|---|---|---|
| as generated | 15,379 | 21,114 | 102,800 |
| without unlinked joins | 14,148 | 19,799 | 100,317 |
| also without generator structure | 11,551 | 17,197 | 93,005 |
| `precedingEvent` and drawn flow links only | 10,069 | 15,702 | 88,952 |
| `precedingEvent` only | 2,037 | 2,123 | 14,463 |
| largest loop, as generated | 1,263 | 1,263 | 10,524 |
| largest, without unlinked joins | 1,263 | 1,263 | 8,001 |
| largest, also without generator structure | 1,263 | 1,263 | 4,423 |
| largest, `precedingEvent` only | 885 | 884 | 1,787 |

Reading it:

1. **Most loop material is drawn, not ordered.** About 10% of cyclic nodes sit on loops `precedingEvent` alone
   closes; adding the drawn flow links gives 74% (S92) and 87% (T28). In the database's own terms, 121 of the 92
   pathways' reactions are on a `precedingEvent` cycle and 1,161 on a cycle of `precedingEvent` or drawn pairs.
   The drawn rule pairs every producer of a glyph with every consumer of it. Where a glyph has one producer and
   one consumer, 86% of the pairs are also a `precedingEvent` (Signal Transduction, 1,117 pairs); where it has
   several of each, 36% (472 pairs from 48 glyphs).
2. **Unlinked joins are the generator's.** They add 1,315 cyclic nodes on S92 (5 pathways) and 2,483 on T28
   (9 pathways), and take Signal Transduction's largest loop from 8,001 to 10,524 and Cell Cycle's from 425 to
   2,017. Two mechanisms, both read in the code:
   - *Merges are transitive* (`_get_or_create_entity_uuid`, union-find in Phase 2). A→B and C→B and C→D linked
     makes A's product D's input. TP53: the tetramer released by USP7 (R-HSA-3215310) or p14ARF (R-HSA-6804996)
     is linked to "MDM2 binds TP53" and so shares a node with the tetramer the ATR, AMPK, ATM and TP53RK
     phosphorylations read (94 joins; the loop is unchanged there). Signal Transduction: PIP3 made by PI3Kγ
     (R-HSA-392300) is PTEN's input (R-HSA-199456) with no link.
   - *A capped reaction's pool reads every produced copy in the pathway* (`_wire_variant_pool_refs`: "the nodes
     some reaction produces"), with no test that the producer is linked to the reader. Signal Transduction: Gβγ
     released by the α2-adrenergic Gz complex (R-HSA-751024) regulates "Membrane estrogen receptors bind SRC"
     (R-HSA-9021596); no `precedingEvent`, not drawn. This is the same "any produced copy" rule amendment 3 removed
     from `_existing`, in a second function.
3. **Structure adopted on purpose closes loops too.** Mitotic G1's 862-node loop is 139 without the specs/102
   supplement pools (in Cell Cycle the same pools are 408 of the 427 unlinked joins). HDR's 454-node loop is 6
   without the ubiquitin pass's depletion edges (the specs/066 rings). In Signal Transduction the structural
   edges (assembly, specialization, depletion) take the largest loop from 8,001 to 2,005; which type does it is
   not traced yet.
4. **Withdrawn:** "the Signal Transduction loop is curated and drawn connectivity" (T28 section above). Of its
   10,524 nodes, 2,005 are a loop of curated edges and curated or drawn links; 853 of `precedingEvent` alone.

Not yet done: the transitive merge and the pool rule are not changed; no arm is registered; the `struct` share
of the Signal Transduction loop is not split by edge type; whether a many-producer glyph is a statement of flow
is a question for Adam.

## Amendment 5 (2026-11-29): exact hand-offs (`LNG_EXACT_HANDOFFS`, generator `90d68ce`)

Builds `20261129-2150_90d68ce_x92_186` (control S92) and `20261129-2150_90d68ce_xt28_186` (control T28). The first
builds (`20261129-2106_7f82ffd_*`) are INVALID: the change made two pools of one catalyst deplete one target, the
depleter pool was named `<stId>::pool::pool`, and the export crashed on WNT and Signal Transduction. Fixed in
`90d68ce` (a pool of pools is named after the entity) with a test.

**Structure** (`loop_provenance_186.py`, `structure_186.py`):

| | S92 | X92 | T28 | XT28 |
|---|---|---|---|---|
| nodes | 201,375 | 201,874 | 797,316 | 799,230 |
| unlinked joins, role input | 148 | 0 | 7,203 | 0 |
| unlinked joins, role catalyst | 101 | 96 | 135 | 50 |
| unlinked joins through pools and splits | 487 | 475 | 3,618 | 3,242 |
| cyclic nodes | 21,114 | 21,254 | 102,800 | 103,619 |
| largest loop | 1,263 | 1,263 | 10,524 | 9,178 |

Signal Transduction 10,524 → 9,178; Cell Cycle 2,017 → 480; Mitotic G1 (92 build) 862 → 480.
Expectations: "input `none` joins fall to zero" held. "Cyclic nodes fall" was WRONG: they rise slightly, because a
producer with several followers writes extra copies. "Signal Transduction stays above 8,000" held.

**Cases, X92 against S92** (fixed / broken; curator and experimental with `DS_SELF_INHIBITOR_COPIES=off`, and
`DS_RNA_TWIN=off` on experimental, as S92 was scored, because the bench guards fire again):

| axis | fixed | broken | net | accuracy |
|---|---|---|---|---|
| curator, all 23,511 | 373 | 253 | +120 | 20,573 → 20,693 |
| curator held-out | 18 | 73 | −55 | 16,723 → 16,668 |
| curator tuning | 355 | 180 | +175 | 3,850 → 4,025 |
| experimental, 845 | 35 | 26 | +9 (p 0.31) | 596 → 605 |
| korkut, 10,448 | 122 | 56 | +66 | 8,436 → 8,502 |

"Fewer than 50 curator cases change class" was WRONG: 783 calls change.

Against the original control g92b the build is still behind: curator 21,249 → 20,693 (102 / 658), experimental
643 → 605 (12 / 50), korkut 8,469 → 8,502 (74 / 41).

By perturbation (curator, against S92):
- TP53 310 / 152. Fixed: CDKN2A, DAXX, ATM, BRCA1. Broken: MDM4, AKT1 and AKT2 knockouts, which now read no change
  where curators expect UP (45 each).
- Mitotic G1 39 / 3 (ABL1, JAK2, SRC, PTK6 knockouts). RUNX2 12 / 0 (PPM1D).
- Held-out losses are whole perturbations that INVERT: PTPN11 in IFN-gamma (34; knockout expected UP reads DOWN and
  the reverse), DOK1 in PTK6 (19), SMAD2 and SMAD3 knockouts in TGF-beta reading UP (10); in RAF the KRAS, NRAS and
  HRAS knockouts read UP (18).

**Reading.** The change does what was asked of the wiring. It is not ready to adopt: a knockout reading UP at its
own pathway's readouts (RAS, SMAD2/3) is not biology, so either the new shared nodes or the dropped producer copies
interact badly with a solver rule that keys on copies (twins, carrier loops, own-product depletion), or the
implementation has a defect. Not traced yet. Lun, HPN and the top-level solves were not run.

**Cause of the inversions (traced the same evening, from the build tables; no solve needed).** Under exact
hand-offs the generator's pool detection stops recognising interconversion cycles, so the solver iterates loops it
used to balance (specs/039):

| pathway | `pools.csv` rows S92 → X92 | `carrier_loops.csv` rows |
|---|---|---|
| RAF/MAP kinase cascade | 56 → 0 | 12 → 60 |
| Signaling by PTK6 | 53 → 0 | 7 → 57 |
| Interferon gamma signaling | 3 → 0 | 1 → 1 |
| TP53 transcription | 25 → 19 | 4 → 15 |

The RAS GDP/GTP cycle is the clearest: with several producers and several followers, RAS:GTP and RAS:GDP are now
several nodes each, and `find_pools` looks for a cycle through single nodes. The cycle is then read as carrier
loops, which hold the free form at baseline, and a RAS knockout reads UP. So the inversions are not the wiring
being wrong; they are the pool and carrier-loop tables not following an entity across its copies. TGF-beta's
SMAD2/3 inversion is not explained by this table (no pool rows either way) and is not traced.

**Cycle detection follows the copies (generator `3f83828`, build `20261130-0009_3f83828_y92_186`, "Y92").**
`find_pools` skipped a step whose reaction writes more than one node of its product ("ambiguous copies"). Under the
flag, when those nodes are copies of one entity, the step ends at each. Pool rows: RAF 0 → 60 (S92 56), PTK6 53,
IFN-gamma 3, TP53 25, as S92.

Cases, Y92 against S92 (same solver settings as above):

| axis | fixed | broken | net | accuracy |
|---|---|---|---|---|
| curator, all 23,511 | 368 | 163 | +205 | 20,573 → 20,778 |
| curator held-out | 18 | 10 | +8 (p 0.19) | 16,723 → 16,731 |
| curator tuning | 350 | 153 | +197 | 3,850 → 4,047 |
| experimental, 845 | 34 | 23 | +11 (p 0.19) | 596 → 607 |
| korkut, 10,448 | 122 | 33 | +89 | 8,436 → 8,525 |

- The inversions are gone: RAF, IFN-gamma (PTPN11), TGF-beta (SMAD2/3) no longer move; PTK6 moves 1 case.
- TP53 is unchanged from X92: curator 305 / 150, experimental 30 / 23, korkut 122 / 0. Its movement is the wiring
  change itself, not the pool tables. Not traced.
- Mitotic G1: curator 39 / 3, korkut 0 / 33. Not traced.
- New non-convergence: Signaling by EGFR, 36 korkut and 18 curator solves (its largest loop grew 376 → 397).

Against the original control g92b: curator 21,249 → 20,778 (105 / 576; held-out 44 / 147), experimental 643 → 607
(12 / 48), korkut 8,469 → 8,525 (74 / 18). The remaining gap to the control is the pathways amendment 3 already
moved (TP53, Mitotic G1, WNT, RUNX1, DSB), where diagram links close loops.

Not done: XT28 was not rebuilt with the detection change; Lun, HPN and top-level solves not run; the capped-pool
rule (amendment 4, mechanism 2) not changed.

**TP53 by perturbation (curator, 51 readouts each; correct in control / S92 / Y92, median fold in brackets).**

| perturbation | control | S92 | Y92 |
|---|---|---|---|
| MDM2 knockout (expected UP) | 50 (4.74) | 0 (1.00) | 1 (1.00) |
| MDM2 over-expression | 50 (0.42) | 0 (1.00) | 0 (1.00) |
| MDM4 over-expression | 50 (0.42) | 0 (1.64) | 0 (1.00) |
| AKT1, AKT2 over-expression | 46 (0.67) | 1 (2.02) | 0 (1.00) |
| AKT1, AKT2 knockout (expected UP) | 1 (1.04) | 49 (2.04) | 1 (1.00) |
| ATM, BRCA1, CHEK2 knockout | 40–43 | 1 | 37–40 |
| CDKN2A, DAXX either way (expected none) | 51 | 1–8 | 49–50 |

Exact hand-offs remove S92's 2.04× artefact (ATM, BRCA1, CHEK2, CDKN2A and DAXX return to the control's answers;
the AKT knockout "gains" of S92 were that artefact). What remains wrong against the control is one thing: every
MDM2, MDM4 and AKT perturbation reads exactly 1.00. In the control MDM2 protein (R-HSA-198644) is two nodes, a
starting copy the knockout pins and a copy made by R-HSA-6795667 (TP53-stimulated MDM2 expression). Since
amendment 2 and 3 it is one node, made by that reaction, a base state of a pool, and the knockout pins only the
MDM2 gene (R-HSA-3700996). Why a pinned gene then leaves the pool at exactly baseline is a solver question (the
cycle balance's supply rule is the first suspect) and is not traced yet.

## Amendment 6 (2026-11-30): `DS_POOL_SUPPLY_REACH=material` on Y92 — NEGATIVE

Almost nothing moves (experimental and korkut: 0 calls changed; curator: 1 call changed, 1 fixed, 0 broken), and the MDM2,
MDM4 and AKT perturbations in TP53 still read exactly 1.00. The suspicion registered in the spec is wrong: the
pool's supply test is not what holds the MDM2 pool at baseline. The first attempt at these arms failed before
solving because Neo4j had been stopped (the bench resolves gene names there); those result folders were removed.

Still to do: one solve of the MDM2 knockout in TP53 on Y92 with the solver's diagnostics, following the value
from the pinned gene (R-HSA-3700996) through R-HSA-3700992 and R-HSA-6795667 to the MDM2 node (R-HSA-198644).

## The MDM2 knockout on Y92, traced with one solve (2026-11-30)

A solver container on Y92 (settings as the curator arm), TP53 pathway, the MDM2 gene root (R-HSA-3700996) pinned
to 0 and to 80×.

- The pin propagates. Knockout: R-HSA-3700992, MDM2 (R-HSA-69486, R-HSA-198644) and p-MDM2 (R-HSA-198638) all read
  0. Over-expression: all read the 100× ceiling. The gene-to-protein route is intact, and the pool is not frozen.
  (Amendment 6's premise was wrong for this reason, not only its remedy.)
- TP53 does not answer because of the hand-off change itself. The TP53 tetramer (R-HSA-3209194) is now two nodes:
  - one written by tetramerisation alone (R-HSA-6804762), read by the 19 reactions that only it precedes: the ATM,
    ATR, AMPK and TP53RK phosphorylations and the transcription steps the readouts sit behind;
  - one written by tetramerisation, USP7 (R-HSA-3215310) and p14ARF (R-HSA-6804996), read by "MDM2 binds TP53"
    (R-HSA-5633460) and R-HSA-6791409, and a state of the TP53–MDM2 pool.
  In the control both were one node: MDM2 binding and the phosphorylations drew on the same TP53, the pool balance
  moved that node when MDM2 was removed (MDM2 knockout 4.74×), and the readouts followed. Under exact hand-offs
  MDM2 acts only on the copy that it alone reads. Under the knockout the readout-side copy stays at baseline.

**What this means.** The transitive merge was not only a side effect. Two reactions that consume one product
compete for it, and a shared node is how the network (through the pool balance and depletion edges) lets one
consumer change what the other sees. Exact hand-offs give each group of consumers its own copy, so a degrader or
sequesterer no longer reduces what the other consumers read. `LNG_EXACT_HANDOFFS` as built removes a real effect
(MDM2 on TP53: 50 of 51 curator readouts in the control, 1 of 51 here). Not recommended for adoption as it stands.

## Amendment 7 (2026-11-30): loop LENGTH, not component size (`loop_lengths_186.py`)

Adam (2026-11-30): loops that large indicate something very wrong; loops should max out at about 20 nodes; make the
fix complete enough to turn on. The "largest loop" reported so far is a strongly connected component, not a loop
length. Measured now: for every cyclic node, the shortest loop through it, in nodes (entities and reactions count).

| build | cyclic nodes | shortest loop ≤ 20 | 21–50 | 51+ | longest |
|---|---|---|---|---|---|
| control g92b (92 pathways) | 15,379 | 15,027 (97.7%) | 352 | 0 | 49 |
| T28 (top-level) | 102,800 | 95,227 (92.6%) | 4,020 | 3,553 | 100 |
| XT28 (top-level, exact hand-offs) | 103,619 | 96,582 | 3,941 | 3,096 | 94 |

Component size is mostly variant copies of short loops: the 1,263-node component (R-HSA-5617472) is 3 Reactome
reactions and 3 entities on a 6-node loop; Gene expression's 4,423-node component is 8 reactions, longest loop 18.
The long loops are in two components: Signal Transduction (281 reactions, longest 94, median 18) and Cell Cycle
(68 reactions, median 76).

- **Cell Cycle:** exact hand-offs remove them (nodes with a loop over 50: 1,071 → 0; longest 100 → 29).
- **Signal Transduction:** they do not (2,482 → 3,096). One 88-node loop traced join by join (PI3K → AKT → USP8 →
  RNF41 → ERBB3 → ERBB2 → SHC1 → RAS → RAF → ERK → FGFR2 → CBL:GRB2 → EGFR → CDC42 → PAK1 → Gβγ → ESR:SRC → PI3K):
  31 of its 44 joins are curated (28 `precedingEvent`, 3 drawn). The cascades are chained by generator-made links:
  three ubiquitin-pass depletion edges (ERBB3:RNF41 ⊣ ERBB3, an FGFR2:CBL:GRB2 pool ⊣ GRB2, an EGFR:CBL:CDC42
  pool ⊣ CDC42), two pools reading every produced copy (GRB2:SOS1 into the RAS GEF pool; Gβγ into the ESR:SRC
  regulator pool), one boundary assembly edge (ESR:SRC complex into the PI3K-containing catalyst), one capped split
  and one specialization bridge.

What-if on XT28, leaving an edge type out of the graph (no rebuild; nodes whose shortest loop is over 20):

| left out | Signal Transduction: nodes over 20, longest, largest component | Cell Cycle |
|---|---|---|
| nothing | 5,968, 94, 9,178 | 18, 29, 480 |
| depletion | 1,267, 40, 3,500 | 18, 29, 480 |
| assembly | 3,617, 94, 6,827 | 18, 29, 480 |
| specialization | 2,216, 109, 3,837 | 22, 29, 480 |
| variant_pool | 175, 40, 2,005 | 8, 31, 425 |
| depletion and variant_pool | 135, 40, 2,005 | 8, 31, 425 |
| all four | 124, 28, 2,005 | 2, 22, 425 |

Pools are the main cause in Signal Transduction and depletion the second. Dropping every pool edge is a what-if,
not a rule (linked pools are legitimate); the rule is amendment 4's mechanism 2, a pool reading only copies made
by reactions linked to its reader.

## Amendment 8 (2026-11-30): pools read only linked copies (`LNG_POOL_LINKED_ONLY`)

Builds `20261130-1006_de87bd4_p92_186` (control S92) and `20261130-1006_de87bd4_pt28_186` (control T28).

**The first builds leave the specs/102 regulations inert, so their Mitotic G1 and Cell Cycle results are INVALID.**
The summation regulators are `<stId>::pool` references wired by the same function; no `precedingEvent` or drawn
link joins a rule's source reaction to its targets, so the flag read them as unlinked. (I had told Adam the rule
did not touch them; that was wrong.) Fixed in generator `048f3bd`: a rule's named source reaction is the link for
its pool. Rebuild: P92b.

Valid from the first builds:
- Pool and carrier-loop tables on P92 are identical to S92 (712 and 3,391 rows; no pathway differs).
- Unlinked joins through pools on the 92 pathways: 487 → 51.
- **Signal Transduction (PT28 against T28):** largest component 10,524 → 3,499; longest shortest loop 94 → 50;
  nodes whose shortest loop is over 50: 2,482 → 0; over 20: 5,394 → 2,769. Expectations: "largest under 6,000"
  held, "over 20 under 2,500" narrowly missed.
- All 28 pathways: nodes on a loop over 50 fall 3,553 → 1,073, all remaining in one Cell Cycle component (median
  shortest loop 100), which exact hand-offs remove (amendment 7). The two changes are complementary.
- P92 cases against S92 (Mitotic G1 invalid as above): curator 138 / 195, experimental 5 / 19, korkut 70 / 4. WNT
  moves for a real reason not yet traced (curator 46 / 36, experimental 0 / 6). "Fewer than 100 curator calls
  change" was wrong (396).

## Amendment 10 (2026-11-30): what makes every long loop (`loop_causes_186.py`, T28)

Adam (2026-11-30): keep diving; the generator must be right before the solver; the target is 95% against curators.
For every node whose shortest loop is over 20 nodes the loop was walked and every join classified.

T28, 102,800 cyclic nodes, 7,573 on a loop over 20:

| the loop uses (a loop can use several) | nodes |
|---|---|
| a pool edge (`variant_pool`) | 5,689 |
| a depletion edge | 5,671 |
| a capped split (`variant_split`) | 5,624 |
| a boundary assembly edge | 3,748 |
| a specialization bridge | 3,732 |
| an unlinked join (transitive merge) | 1,430 |
| a recycle edge | 1,147 |
| a specs/102 regulation | 19 |
| nothing: every join curated or drawn | 348 |

95.4% of long-loop nodes are on a loop that needs a generator-made edge. The 348 that do not are 22 distinct loops,
the longest 36 nodes (18 reactions), and each is a recognisable cycle: the visual retinoid cycle (15 reactions),
purine synthesis around PRPP amidotransferase (12–14), NOTCH3 processing and signalling (13–14), chaperone-mediated
autophagy and LC3 lipidation (12–14), nucleotide excision repair (12–18), clathrin-coated pit assembly (11–12),
the Cdc25C / cyclin B activation loop (11), lagging-strand synthesis (11), and TP53–MDM2–USP7 with AKT (11).

So Reactome's own long loops top out at 18 reactions, in line with Adam's expectation; everything longer is ours.
Generator features to check for correctness, in the order they appear on long loops: pools and capped splits
(`LNG_CAPPED_SPLIT_PRODUCED` is this spec's own amendment 1), ubiquitin-pass depletion, boundary assembly,
specialization bridges, transitive merges, recycle edges.

## Amendment 9 (2026-11-30): the specs/102 regulations switched off (N92, `20261130-1059_8a4cb5a_n92_186`, against S92)

| axis | fixed | broken | net |
|---|---|---|---|
| curator (all in Mitotic G1, all tuning; held-out 0) | 96 | 193 | −97 |
| experimental (Mitotic G1) | 9 | 16 | −7 (p 0.23) |
| korkut (Mitotic G1) | 63 | 4 | +59 |

Mitotic G1's largest component falls 862 → 493 nodes (the expected 139 was wrong: 139 was the figure without any
unlinked join); its longest shortest loop is 35 nodes either way. So on the current wiring the regulations are
worth about 97 curator tuning cases and 7 experimental cases and cost 59 korkut cases; 96 curator cases are
right only without them. The two fit axes disagree. Decision is Adam's; the regulations are unchanged except for
the E3 scope correction.

**Amendment 8, second defect.** P92b (`20261130-1124_048f3bd_p92b_186`) is identical to P92 in Mitotic G1's pools:
the link fix had no effect because catalyst and regulator edges carry no `edge_reaction_id`, so the rule found no
reader for any catalyst or regulator pool and read all of them as unlinked (in Mitotic G1, eight pools, 176
produced members → 0). My unit test put a reaction id on the regulator edge, which real data never has. Fixed in
generator `c3dd49d` (the reader is the reaction copy the edge points at, as `_wire_capped_outputs` does) with a test
shaped like real data. **P92, P92b and PT28 are all INVALID as measures of the rule, and the Signal Transduction
figures above (10,524 → 3,499, longest 94 → 50) are WITHDRAWN** until re-measured: they came from disconnecting
every catalyst and regulator pool.

## Amendment 11 (2026-11-30): the common cause is identity joins across sub-pathways

All on T28 (no fix applied), no rebuild. Scripts kept as run under `bench/analysis/186/whatif/` (ad hoc, untested).

**One edge type left out at a time** (`DROP_EDGE_TYPES`; nodes whose shortest loop is over 50):

| left out | Signal Transduction | Cell Cycle |
|---|---|---|
| nothing | 2,482 | 1,071 |
| depletion | 0 | 0 |
| variant_pool | 0 | 1,073 |
| variant_split | 0 | 1,071 |
| assembly | 1,710 | 0 |
| recycle | 2,482 | 0 |
| specialization | 964 | 1,071 |

A long loop needs several generator-made edges at once, so removing any one class breaks it. Immune System's 390
nodes over 20 need depletion only; DNA Repair's 341 answer to none of these (unlinked merges and curated cycles).

**Depletion targets.** The ubiquitin pass draws a ligase's depletion edge to "all network UUIDs of the substrate
protein stId": every node of that entity in the pathway. Edges whose target actually feeds the depleter (a directed
path target → depleter): Immune System 25 of 1,706, Signal Transduction 94 of 497, Cell Cycle 17 of 53. Keeping only
those: Immune System over 20: 390 → 0; Signal Transduction 5,394 → 4,385; Cell Cycle unchanged.

**The Cell Cycle 100-node loop, traced:** telomere extension → H3.3 deposition → *assembly*: the deposited H3-4
becomes a component of the H2AFX nucleosome that meiotic recombination reads → meiotic recombination → *assembly*:
released TOP3A → BLM:TOP3A:RMI → DNA2:BLM… → the ATR-carrying DSB complex, catalyst of "ATR phosphorylates TP53" →
TP53 → p21 expression → *assembly*: p21 into cyclin E/A:CDK2:p21 → SCF(Skp2) → (unlinked merge) → p-RBL2:SCF ⊣
p-RBL2 → *recycle* → RBL2:E2F4 → CCNA2 expression → *assembly*: cyclin A into the CCNA:CDK2 that regulates
telomerase recruitment → telomere extension. 37 joins are `precedingEvent`.

**Reading.** Every mechanism on the long loops is one thing: the generator joins two positions because they hold
the same entity, with no curated link (a starting complex assembled from any existing copy of a component,
specs/030; a ligase depleting every copy of its substrate; a pool reading every produced copy, specs/046; a
merged node serving unlinked pairs). Each was adopted on the 92 benchmark pathways, where a pathway is small enough
that same-entity and linked nearly coincide. Adam's rule of 2026-11-03 is that pathways join only through curated
connections, never shared molecules; a top-level build breaks it between its own sub-pathways.

**Scope what-if:** a generator-made edge (assembly, depletion, pools, splits, specialization, recycle, set_member)
is dropped when its two ends share no lowest-level pathway (the pathway that directly holds a reaction; an entity
node takes the pathways of the reactions it touches).

| pathway | as built: over 20 / over 50 / largest | cross-pathway generator edges dropped | no generator edge at all |
|---|---|---|---|
| Signal Transduction | 5,394 / 2,482 / 10,524 | 271 / 0 / 3,277 | 171 / 0 / 2,849 |
| Cell Cycle | 1,162 / 1,071 / 2,017 | 13 / 0 / 425 | 9 / 0 / 425 |
| Immune System | 390 / 0 / 1,574 | 390 / 0 / 1,542 | 0 / 0 / 499 |
| DNA Repair | 341 / 0 / 620 | 279 / 0 / 608 | 287 / 0 / 608 |

Scoping removes the long loops of Signal Transduction and Cell Cycle almost as completely as removing every
generator-made edge would; Immune System's are within one pathway and need the depletion-target correction. The
what-if over-drops in two places (capped splits and specialization bridges follow a curated `precedingEvent` and
should cross pathways), so a real rule would keep more.

## Amendment 8, corrected rule (P92c, `20261130-1230_c3dd49d_p92c_186`, against S92)

Checked on three pathways before the full build: every pool of Mitotic G1 (10) and WNT (14) has the same members
as S92; RAF changes two pools (the p-MAPK pool no longer reads the ERK that DUSPs release; 3 keys).

- Networks differ from S92 in 2 of 92 pathways (RAF: two more nodes; Chromatin modifying enzymes: one edge fewer).
  Pool and carrier-loop tables identical except one row in Cell junction organization (also in P92b; not explained).
- Curator 0 fixed / 0 broken (0 calls changed); experimental 0 / 0; korkut 18 / 0, all RAF.

So on the benchmark the rule is nearly a no-op and harmless; every case the first two builds moved was the bug.
The top-level measurement (PT28c) is pending.

**Amendment 8 on the top-level build (PT28c, `20261130-1230_c3dd49d_pt28c_186`, against T28): almost no effect.**
Signal Transduction: largest component 10,524 → 10,393, longest shortest loop 94 → 94, nodes over 50: 2,482 →
2,369, over 20: 5,394 → 5,488. Cell Cycle and Immune System unchanged. The earlier improvement was entirely the
reader bug. Why the correct rule does little: a member node passes if ANY reaction that makes it is linked to the
pool's reader, and with the transitive merge one node is made by linked and unlinked reactions together. The rule
is correct and harmless; it is not the lever for long loops.

## Amendment 12, first check (Cell Cycle alone, `20261130-1354_614b41b_qcc_186`, against T28's Cell Cycle)

A first attempt did not run: `LNG_IDENTITY_SCOPE` was not registered and the generator's unknown-option guard
refused it (nothing built; folder removed; registered in generator `614b41b`).

With `LNG_IDENTITY_SCOPE=leaf` and `LNG_UB_DEPLETION_UPSTREAM=1` (and the pool rule): largest component 2,017 →
474; longest shortest loop 100 → 29; nodes over 50: 1,071 → 0; over 20: 1,162 → 15 (the no-rebuild what-if gave
13). Build log: 1,635 produced copies in another lowest-level pathway not joined into root complexes; 45 copies
not depleted because they do not feed the ubiquitination. Full builds Q92 and QT28 follow.

## Amendment 13 (2026-11-30): two-way faithfulness check (`fidelity_186.py`), baseline on S92

Adam (2026-11-30): once the loops look solved, "do as many checks as possible to make sure it is faithful to the
annotations in the graph database / diagrams." The script checks the whole network of every pathway in both
directions and writes every failing item. Baseline, before the scope rule (S92, 92 pathways):

| check | pass | fail |
|---|---|---|
| F1 every reaction edge is in Neo4j in that role and sign | 224,860 | 262 (the specs/102 regulations: Mitotic G1 258, S Phase 4) |
| F2 every variant's chosen members belong to its sets | 54,170 | 0 |
| F3 every join between two reactions is linked | 5,654 (`precedingEvent` 4,327, drawn flow 1,108, drawn regulator 218, same reaction 1) | 195 in 27 pathways |
| R1 every reaction of the pathway is present | 4,976 | 0 |
| R2 every curated participant is represented | 19,548 | 0 |
| R3 every `precedingEvent` hand-off is joined | 3,901 (666 more share no entity) | 2 (R-HSA-9604834 → R-HSA-9604829; R-HSA-983140 → R-HSA-983156) |
| R4 every drawn link is joined | 4,847 | 5 in 4 pathways |

Generator-made edges, counted not judged: assembly 168,900, dissociation 60,903, variant_pool 7,547, set_member
1,270, variant_split 1,226, depletion 622, specialization 203, recycle 4, released_twin 1.

So nothing curated is lost (R1, R2 clean; 7 hand-offs or drawn links unjoined), and of what the network asserts
about reactions the only content not in Neo4j is the supplement. The unfaithful part is the 195 unlinked joins and
the generator-made edges, which is what amendments 11 and 12 address. This is the yardstick for Q92 and QT28.

## Amendment 12 results (Q92, `20261130-1356_614b41b_q92_186`, against S92) and what the refused joins are

Tables and fidelity: pool and carrier-loop tables as S92; `fidelity_186.py` identical to the S92 baseline on every
curated line (edges, reactions, participants, hand-offs, drawn links), unlinked joins 195 → 187, depletion 622 → 513.
Build log: 1,995 produced copies in another lowest-level pathway not joined; 2,445 substrate copies not depleted.

| axis | fixed | broken | net | accuracy |
|---|---|---|---|---|
| curator, 23,511 | 106 | 204 | −98 | 20,573 → 20,475 |
| curator held-out | 19 | 8 | +11 | 16,723 → 16,734 |
| experimental, 845 | 24 | 17 | +7 (p 0.35) | 596 → 603 |
| korkut, 10,448 | 80 | 0 | +80 | 8,436 → 8,516 |

The curator loss is Mitotic G1 (54 / 179; elsewhere 52 / 25), and there it is the scope rule alone (76 copies
refused; the depletion rule changed nothing). Broken: PPP2R1A, RBL1, RBL2, ABL1, JAK2, SRC, PTK6, CDKN2A
perturbations now read no change. On the measured axes Mitotic G1 gains (experimental 22 / 12, korkut 29 / 0).
Against the original control g92b: curator 21,249 → 20,475, experimental 643 → 603, korkut 8,469 → 8,516.

**Are the refused joins in the database or on the diagrams? (Adam, 2026-11-30.)** Checked for Mitotic G1
(`whatif/cross_pathway_joins_186.py`, S92 network): 42 distinct joins of a produced protein into a starting complex
across lowest-level pathways. `precedingEvent`: 0 of 42. Drawn link: 0 of 42. 38 have both reactions on the same
diagram (Mitotic G1's own) and the diagram does not connect them: the product is one glyph, the complex that
contains it another, with no line between. 4 are on different diagrams. The website renders these files.

In Neo4j, of the 20 proteins that gene-expression reactions make in Mitotic G1, 10 are the input of no reaction
anywhere in Reactome: CCNA1, CCNA2, CCNE1 (the cytosolic copy; its `precedingEvent` follower, "Formation of Cyclin
E:Cdk2 complexes", takes a different entity), CDK1, E2F1, POLA1, DHFR, RRM2, TK1, TYMS. The complexes that hold
cyclin A, cyclin E, CDK1 and E2F1 exist only as starting complexes; nothing forms them from the expressed protein.
So these joins are the generator filling a gap in the event graph, not reading a link. Each is a concrete
curation item.

**Scope level what-if (T28, no rebuild; nodes over 20 / over 50):**

| scope: a generator edge is kept when its ends share… | Cell Cycle | Signal Transduction | Immune System |
|---|---|---|---|
| a lowest-level pathway | 13 / 0 | 271 / 0 | 390 / 0 |
| that or a parent | 15 / 0 | 276 / 0 | |
| that, a parent or a grandparent | 15 / 0 | 276 / 0 | |
| any pathway below the top-level one | 162 / 71 (longest 85) | 276 / 0 | 390 / 0 |
| (as built) | 1,162 / 1,071 | 5,394 / 2,482 | 390 / 0 |

## Amendment 12 on the top-level build (QT28, `20261130-1356_614b41b_qt28_186`, against T28), and a corrected classification

Loop lengths (nodes whose shortest loop is over 20 / over 50; longest):

| pathway | T28 | QT28 |
|---|---|---|
| Cell Cycle | 1,162 / 1,071; 100 | 15 / 0; 29 |
| Immune System | 390 / 0; 39 | 0 / 0; 16 |
| DNA Repair | 341 / 0; 36 | 335 / 0; 36 |
| Signal Transduction | 5,394 / 2,482; 94 (largest component 10,524) | 2,681 / 1,103; 67 (3,788) |
| all 28 | 7,573 / 3,553; 100 | 3,301 / 1,103; 67 |

Expectation "no node over 50" FAILED (1,103 remain, all Signal Transduction); "over 20 under 1,200" FAILED (3,301).

**Correction to amendment 10.** `loop_causes_186.py` counted every pool or split edge as a generator-made cause.
Traced on QT28's longest loop (67 nodes: ERBB2/ERBB3 → GRB2:SOS1 → RAS → RAF → ERK → ERK phosphorylates FRS2 on
FGFR2 → FGFR2 → PI3K → AKT → USP8 → RNF41 ⊣ ERBB3): the GRB2:SOS1 complex is a curated member of the set "RAS GEFs"
(R-HSA-5672601) and its producer R-HSA-1250486 is a `precedingEvent` of "RAS GEFs promote RAS nucleotide exchange"
(R-HSA-5672965), as are 29 other receptor reactions. The pool is only how a set-valued catalyst is written. The
script now follows a run of pass-through nodes between two reactions and calls it curated when those two
reactions are linked (`pool_unlinked` otherwise). **"Reactome's own long loops top out at 18 reactions" is
WITHDRAWN**: it excluded every loop through a linked pool.

Corrected, nodes on a loop over 20 by what the loop needs (a loop can need several):

| | T28 (7,573) | QT28 (3,301) |
|---|---|---|
| nothing: every join curated or drawn | 1,531 | 1,744 |
| a depletion edge | 5,671 | 1,208 |
| a boundary assembly edge | 3,748 | 0 |
| a specialization bridge | 3,732 | 525 |
| an unlinked join (merge) | 1,430 | 371 |
| a recycle edge | 1,147 | 0 |
| a pool between unlinked reactions | 847 | 64 |

33 distinct fully curated long loops in both builds. So 20% of long-loop nodes were on curated loops before the
rules and 53% after; the rules removed every long loop that needed an assembly or recycle edge. What is left
besides curated loops: depletion edges whose target does feed the depleter (the generator's own model of a curated
ubiquitination or dephosphorylation), specialization bridges (drawn from a `precedingEvent`, specs/067), and
unlinked merges (DNA Repair).

## Amendment 15 (2026-11-30): do identity joins connect otherwise-disjoint parts? (what-if, no rebuild)

Adam (2026-11-30): "if terminal outputs were to link to root inputs at will there would be loops everywhere as
every root input in general becomes a terminal output at some point … but connecting different parts of the graph
that were disconnected without it sounds good. so you could look for other circumstances where we end up connecting
different parts of the graph that would otherwise be disjoint. maybe we would find another heuristic."

**Parts of the whole network do not discriminate** (`whatif/disjoint_joins_186.py`, T28): without the identity
joins the network is one weakly connected part (Cell Cycle 84,785 of 84,800 nodes; Signal Transduction 102,385 of
106,812), because every reaction reads the pathway's one starting copy of each entity. No join is "between parts".
In Signal Transduction removing every identity join into a starting complex changes the loops very little (nodes
over 20: 5,394 → 5,363): there the long loops come from depletion, not from these joins.

**Islands of curated reactions do** (`whatif/island_joins_186.py`): an island is a group of the pathway's reactions
connected by `precedingEvent` or drawn links. A join is between islands when the reaction that makes the copy and
the reactions that read the starting complex share no island.

| | Cell Cycle (T28) | Signal Transduction (T28) | Mitotic G1 (S92) |
|---|---|---|---|
| reactions / islands (single-reaction islands) | 474 / 38 (19) | 2,589 / 282 (156) | 101 / 6 (5) |
| identity joins | 592 | 1,267 | 37 |
| between islands: expression / other | 2 / 213 | 28 / 436 | 1 / 0 |
| inside one island: expression / other | 20 / 357 | 4 / 799 | 17 / 19 |
| islands on a cycle of between-island joins | 0 | 0 | 0 |
| nodes over 20 / over 50, as built | 1,162 / 1,071 | 5,394 / 2,482 | 135 / 0 |
| … between-island joins only | 15 / 0 | 5,392 / 2,484 | 0 / 0 |
| … expression joins only | 91 / 0 | 5,363 / 2,455 | 123 / 0 |
| … no identity join | 15 / 0 | 5,363 / 2,455 | 0 / 0 |

- Between-island joins never close a loop: with only those kept the loops are exactly those of no join at all, and
  no cycle of islands exists. Adam's criterion holds as stated.
- Expression joins are mostly INSIDE an island (41 of 72) and do close loops: Mitotic G1's 123 nodes over 20
  (longest 39) are the E2F → cyclin → CDK → RB → E2F feedback, a real loop that the expression rule sanctions.
- What neither criterion allows is the inside-island, non-expression joins (357, 799, 19): a product of an
  ordinary reaction made a component of a starting complex within an already-connected group. Those are the
  "terminal output linked back to a root input" of Adam's remark, and in Cell Cycle they are what makes the
  100-node loop.

Candidate rule from this: allow an identity join when the copy is made by gene expression (amendment 14) OR the
join connects two islands and adds no cycle of islands; refuse the rest. Not built yet (E92/ET28 are building).

## Amendment 14 results: the expression rule (E92, `20261130-1600_0aec311_e92_186`)

Tables and fidelity: pool and carrier-loop tables identical to S92 (no pathway differs); `fidelity_186.py` identical
to the S92 baseline on every curated line. Build log: 2,466 produced copies not made by gene expression not joined;
22 starting copies read their expressed copy. The build took three hours instead of 45 minutes (cause not
established; no errors).

| axis | S92 (no rule) | Q92 (`leaf`) | E92 (`expression`) | E92 vs S92 fixed / broken | E92 vs Q92 |
|---|---|---|---|---|---|
| curator, 23,511 | 20,573 | 20,475 | 20,562 | 49 / 60 | 194 / 107 |
| curator held-out, 18,481 | 16,723 | 16,734 | 16,701 | 25 / 47 | 10 / 43 |
| experimental, 845 | 596 | 603 | 592 | 2 / 6 | 12 / 23 |
| korkut, 10,448 | 8,436 | 8,516 | 8,496 | 62 / 2 | 44 / 64 |

Original control g92b: curator 21,249, held-out 16,834, experimental 643, korkut 8,469.

- **My expectation was wrong:** Mitotic G1's curator loss under `leaf` IS recovered (against Q92: 177 / 54; against
  S92: 0 / 2). The PPP2R1A, RBL1, RBL2 and tyrosine-kinase cases depended on expression joins that cross
  lowest-level pathways, which `leaf` cut and `expression` allows.
- Curator against S92 by pathway: WNT 24 / 11, DNA Damage Bypass 10 / 0, Hedgehog 5 / 22, RUNX1 1 / 12, EGFR 0 / 5,
  NODAL 0 / 4, beta-cell development 4 / 0, Chromatin modifying enzymes 4 / 0. Held-out −22 (p 0.013).
- korkut: RUNX3 transcription (R-HSA-8878159) 44 / 2 is new; RAF 18 / 0 is the pool rule. Against Q92 it gives back
  TP53 (0 / 33) and Mitotic G1 (0 / 29): those korkut gains of `leaf` came from cutting cross-pathway expression joins.
- Loop lengths on the 92 pathways: nodes over 20: 948 → 914; over 50: 0 → 35; longest 40 → 62. TGF-beta 45 → 0;
  Mitotic G1 135 → 123; **Hedgehog 34 → 69 with a new 62-node loop**: Hh binds BOC:PTCH1 → SMO → GLI freed from SUFU
  → GLI drives PTCH1 expression → the expressed PTCH1 is the PTCH1 of BOC:PTCH1. That is the PTCH1 negative feedback
  (a real loop, closed by the join the rule sanctions). The "refuse a copy the starting node can reach" guard let it
  through because it runs before specialization bridges are added (GLI:SUFU → GLI3:SUFU closes the path later):
  a pre-existing ordering weakness. Hedgehog's curator loss (22) coincides with this loop and is not traced.

**Amendment 14 on the top-level build (ET28, `20261130-1600_0aec311_et28_186`; nodes over 20 / over 50; longest):**
Cell Cycle 137 / 0; 40 (T28 1,162 / 1,071; 100 — QT28 15 / 0; 29). Immune System 0 / 0. DNA Repair 335 / 0. Signal
Transduction 2,716 / 1,138; 67 (as QT28: its long loops are depletion and specialization, not these joins). All 28:
3,458 / 1,138. Expectations held (no loop over 50 in Cell Cycle or Immune System; Signal Transduction as QT28).

## Amendment 16 results: expression plus between-islands (I92, `20261130-1957_e7715db_i92_186`)

Tables as every recent build (one extra pool row in Cell junction organization). Build log: 1,836 joins refused
(E92: 2,466), 189 joins between islands, 22 starting copies reading their expressed copy.

| axis | E92 | I92 | I92 vs E92 fixed / broken | I92 vs S92 |
|---|---|---|---|---|
| curator, 23,511 | 20,562 | 20,568 | 14 / 8 (WNT 8 / 4, EGFR 5 / 0, Chromatin modifying enzymes 0 / 4) | 41 / 46 |
| curator held-out | 16,701 | 16,703 | 6 / 4 | 21 / 41 |
| experimental, 845 | 592 | 594 | 2 / 0 (WNT) | 2 / 4 |
| korkut, 10,448 | 8,496 | 8,496 | 0 / 0 | 62 / 2 |

As expected: fewer than 60 curator calls change against E92 (32). On the benchmark pathways the islands rule is
nearly inert. Superseded as the base by amendment 17 (Adam's loop rule), which allows every between-island join.

## Amendment 17 results (2026-12-01): an identity join may not close a loop

Generator branch `loop-free-186` (`d2b3ffc`), built through `LOGIC_NETWORK_GENERATOR=~/gitroot/lng-186-loopfree`.

**Two findings on the way.**
- IT28 (amendment 16, expression plus between-islands) brought Cell Cycle's long loop back: nodes over 20 / over 50
  137 / 0 (ET28) → 1,208 / 1,071, longest 100; 6,411 between-island joins. The what-if had said between-island joins
  never close a loop; in the build they do, through edges the island guard did not track (expression joins, and
  edges added after assembly). A rule tested while the network is still being built leaks.
- The first trial of `loop_free` cut nothing in Mitotic G1: the recycle and released-twin edges are appended by the
  pool export AFTER the network is written, so the test ran on an incomplete network (by hand, 14 joins lay on
  loops in the written files). Fixed: the step derives those late edges first, counts them, cuts, and repeats
  until nothing is cut (test added). The three faulty trial builds were removed.

**Builds:** L92 `20261130-2232_d2b3ffc_l92_186` (`loop_free`), LE92 `…_le92_186` (`loop_free_expression`), LW92
`…_lw92_186` (`loop_free_wide`: every unfed reaction input also reads produced copies of the same entity, small
molecules excepted, then the loop test). Controls S92 (no identity rule) and E92.

| | L92 | LE92 | LW92 |
|---|---|---|---|
| identity joins in the written networks | 1,021 | | 1,242 |
| … lying on a loop (independent check) | 0 | | 0 |
| joins cut for closing a loop | 30 (Mitotic G1 14) | (Mitotic G1 4) | 474 of 665 added |
| pool / carrier-loop tables against S92 | same (one row, Cell junction organization) | | CHANGED in 3 pathways: L1CAM pools 7 → 0, Cell junction organization 3 → 0, Insulin receptor 4 → 12 |

Cases against S92 (fixed / broken; accuracy):

| axis | S92 | L92 `loop_free` | LE92 `loop_free_expression` | LW92 `loop_free_wide` |
|---|---|---|---|---|
| curator, 23,511 | 20,573 | 20,490 (42 / 125) | 20,585 (18 / 6) | not run yet |
| curator held-out, 18,481 | 16,723 | 16,730 (7 / 0) | 16,730 (7 / 0) | |
| experimental, 845 | 596 | 607 (18 / 7, p 0.04) | 592 (0 / 4) | 609 (20 / 7, p 0.02) |
| korkut, 10,448 | 8,436 | 8,483 (47 / 0) | 8,454 (18 / 0) | stopped part-way |

- Everything outside Mitotic G1 is the same in L92 and LE92: curator WNT 11 / 4, DNA Damage Bypass 4 / 0, Hedgehog
  2 / 0, RUNX2 1 / 0; korkut RAF 18 / 0 (the pool rule).
- **Mitotic G1 is the whole difference**, and the axes disagree about it. Cutting its 14 loop-closing joins (the
  E2F → cyclin → CDK → RB feedback): curator 24 / 121, experimental 18 / 4, korkut 29 / 0. Keeping them (LE92):
  curator 0 / 2, experimental 0 / 1, korkut 0 / 0.
- Expectations: "no identity join on a loop" held; "curator between Q92 and S92" held for L92 (20,490); "Mitotic G1
  may lose under `loop_free` and keep under the exception" held. "Hedgehog returns to S92's answers" held (2 / 0).

LW92's korkut and curator, and the top-level builds LT28 / LET28 / LWT28, were stopped at Adam's request (CPU for
a call, 2026-12-01 11:00) and are to be re-run. The eleven invalid and throwaway builds named in earlier sections
were deleted on 2026-11-30 with Adam's approval (disk space); their names stay in this record.

**Mitotic G1 under `loop_free`, by perturbation (L92 against S92).**
- Curator calls that change: RBL1 knockout 16 and over-expression 14, RBL2 knockout 9, PPP2R1A knockout 14 and
  over-expression 15, and ABL1 / JAK2 / PTK6 / SRC knockout and over-expression 6 each all go from the expected
  change to "none" (broken); CDKN1B over-expression 14 goes UP → DOWN (fixed); MYC and MAX over-expression 2 each
  go UP → none (fixed).
- Experimental calls that change: RBL1 knockout 9 and RBL2 knockout 7 go UP → none and are FIXED, because the
  experiments measured no change there.
- 24 cases have the same perturbation and readout on both axes. In 16 (RBL1, RBL2 knockout) the curator expects UP
  and the experiment measured no change: the "gain" from cutting the joins is this label disagreement. Where the
  two agree, cutting loses more than it gains: CDK4 knockout (DOWN), PPP2R1A knockout (UP) and SRC over-expression
  (UP) go to "none" (3 broken), RB1 knockout goes UP → none (1 fixed), AKT1 stays wrong both ways.

So the joins that close the E2F feedback carry routes both truths agree on, and the experimental gain from cutting
them is knockouts of p107 or p130 that the cell did not respond to (one of two redundant pocket proteins). That
argues for `loop_free_expression` over `loop_free` in Mitotic G1, and puts the RBL1/RBL2 question with the open
item "should knocking out one of several alternatives read as no change".

**LW92 (`loop_free_wide`) completed.** Its curator arm first stopped at the `DS_RNA_TWIN` guard (the network now
makes that join itself); re-run as `lw92_186xx` with `DS_SELF_INHIBITOR_COPIES=off` and `DS_RNA_TWIN=off`.

| axis | S92 | L92 | LE92 | LW92 | LW92 vs L92 fixed / broken |
|---|---|---|---|---|---|
| curator, 23,511 | 20,573 | 20,490 | 20,585 | 20,441 | 10 / 59 |
| curator held-out | 16,723 | 16,730 | 16,730 | 16,702 | 7 / 35 |
| experimental, 845 | 596 | 607 | 592 | 609 | 2 / 0 |
| korkut | 8,436 | 8,483 | 8,454 | 8,456 of 10,436 scored in both | 3 / 18 |

Against L92 the wide rule loses on curator in WNT 2 / 20, RUNX1 1 / 12, Intrinsic apoptosis 0 / 8, Hedgehog 0 / 8,
DNA Damage Reversal 0 / 6, Cell Cycle Checkpoints 1 / 4, and gains DNA Damage Bypass 6 / 0; korkut loses RAF's 18
and gains 3 in L1CAM (a pathway whose pool table it emptied). Twelve korkut cases stop being scorable: a starting
node that gains an in-edge is no longer a root, so its pin moves. The held-out loss (−28, p 1.5e-5) is the
over-coupling specs/085 and specs/056 found for identity joins, here without loops. `loop_free_wide` is not
better than `loop_free`; not recommended.

**Amendment 17 on the top-level builds** (LT28 `20261201-1129_d2b3ffc_lt28_186`, LWT28 `…_lwt28_186`; LET28 building).

| | T28 | LT28 `loop_free` | LWT28 `loop_free_wide` |
|---|---|---|---|
| identity joins in the written networks | | 13,884 | |
| … lying on a loop (independent check) | | 0 | |
| joins cut for closing a loop | | 75 | 2,700 of 4,316 added |
| Cell Cycle: nodes over 20 / over 50; longest | 1,162 / 1,071; 100 | 15 / 0; 29 | 15 / 0; 29 |
| Immune System | 390 / 0; 39 | 0 / 0; 16 | 0 / 0; 16 |
| DNA Repair | 341 / 0; 36 | 335 / 0; 36 | 335 / 0; 36 |
| Signal Transduction | 5,394 / 2,482; 94 | 2,681 / 1,103; 67 | 2,681 / 1,103; 67 |
| all 28 | 7,573 / 3,553; 100 | 3,301 / 1,103; 67 | 3,301 / 1,103; 67 |

Under `loop_free`, undoing 75 of about 13,960 identity joins (0.5%) gives exactly the loop figures of QT28, which
refused every produced copy in another lowest-level pathway. The other 99.5% of the joins are kept. Expectation
"Cell Cycle at most 20 nodes over 20" held (15). Signal Transduction's remainder is what amendment 12's corrected
classification found: curated loops, depletion edges that feed their depleter, specialization bridges, merges.

**LET28 (`loop_free_expression`, `20261201-1302_d2b3ffc_let28_186`).** 65 joins cut (LT28: 75); 1,002 expressed
proteins exempt. Cell Cycle 91 / 0, longest 32 (LT28 15 / 0, 29); every other pathway as LT28; all 28: 3,377 / 1,103,
longest 67. Keeping the ten loop-closing expression joins costs 76 nodes on loops over 20 and none over 50.

**Amendment 17, summary.**

| | S92 / T28 (no rule) | `loop_free` | `loop_free_expression` | `loop_free_wide` |
|---|---|---|---|---|
| curator, 23,511 | 20,573 | 20,490 | 20,585 | 20,441 |
| curator held-out, 18,481 | 16,723 | 16,730 | 16,730 | 16,702 |
| experimental, 845 | 596 | 607 | 592 | 609 |
| korkut, 10,448 | 8,436 | 8,483 | 8,454 | 8,456 (12 cases unscorable) |
| top-level: joins cut | | 75 | 65 | 2,700 of 4,316 added |
| top-level: nodes over 20 / over 50 | 7,573 / 3,553 | 3,301 / 1,103 | 3,377 / 1,103 | 3,301 / 1,103 |
| Cell Cycle longest loop | 100 | 29 | 32 | 29 |
| identity joins on a loop in the written networks | (not checked) | 0 | (exempt ones only) | 0 |
| pool tables against the control | | same | | changed in 3 pathways |

Recommendation to Adam: `loop_free_expression` as the base (his rule, with the exception he agreed with the
curator); not `loop_free_wide`. The choice between `loop_free` and `loop_free_expression` is Mitotic G1's E2F
feedback: the exception keeps 97 curator cases and three agreed cases, `loop_free` gains 14 experimental and 29
korkut cases that are mostly the RBL1/RBL2 knockout label disagreement. Nothing is adopted; all flags are off by
default; the code is on generator branch `loop-free-186`.

## Issue #303, first look (2026-12-01): which loops the MP-BioPath curators broke and which they left

`bench/analysis/303/mpb_loops_303.py` over the publication repository's 85 pathways that have an unedited export,
an edited network and a hand-edit file. Loops are components of the unedited export (one node per entity per
compartment, so some are same-id artefacts our per-position copies do not have). Builds on specs/034 §10–11.

68 loops, 1,007 cyclic nodes in the exports, 413 after editing: **42 BROKEN** (none of their nodes still cyclic;
every one has a hand deletion inside), **4 PARTLY**, **22 KEPT** (4 of them with a deletion inside). Loop length
does not decide it: of loops whose longest shortest loop is 2–4 nodes, 17 were broken and 9 kept; 5–8: 11 / 7;
9–20: 11 / 4; over 20: 3 / 2. Caution: a KEPT loop in a pathway with no hand edits at all was probably never
reviewed (Transcriptional regulation of pluripotent stem cells; DNA Repair keeps a 141-node loop that its child
DSB Repair breaks with 17 deletions).

What the kept loops are, in pathways that were edited (reactions named from Neo4j):
- HOXB1: "HOXB1 gene is transcribed" → "HOXB1 mRNA is translated" → HOXB1 → its own gene. Autoregulation through
  gene expression.
- Hedgehog, 19 nodes: the GLI:SUFU cycle including "Hh-dependent expression of GLI1 gene".
- EGFR, 11 nodes: PIP3 → GAB1 binds PIP3 → GAB1 phosphorylated → PI3K binds → PI3K makes PIP3 (positive feedback
  through a second messenger). PIP3 pathway, 7 nodes: the PI3K / PIP3 loop. EGFR, 3 nodes: sustained SRC
  activation by SHP2.
- RAF, 12 nodes: the RAS:RAF scaffold cycle (kept, with its set decomposition rewired). MAP kinase activation, 7
  nodes: SCF(βTrCP) and p105.

What they broke, and where they cut:
- Mitotic G1 / S Phase, 10 nodes: the p27 degradation cycle; cut at "Degradation of ubiquitinated p27/p21" →
  the cyclin:CDK2 it releases. WEE1 / cyclin E:CDK2, 4 nodes.
- WNT, 16 nodes: the β-catenin destruction-complex cycle; cut at "Beta-catenin is released from the destruction
  complex" → CTNNB1 and at PP2A's regenerated complex. WNT, 10 nodes: G-protein subunits re-forming the
  heterotrimer.
- Hedgehog, 4 nodes: the PKA catalytic subunit re-forming the PKA tetramer.
- TP53 (partly): TP53 → tetramer and the CHEK1/CHEK2 phosphorylation outputs.
- DSB repair, HDR, NHEJ, NER: releases of repair factors back to their free form (ATM, the BRCA1-A components…).

First reading, to be tested rather than believed: the curators KEPT loops that are regulation — feedback through
gene expression, or a product that recruits or activates its own enzyme — and BROKE loops that are recycling — a
reaction releasing a component unchanged, which then re-enters an earlier step — and they cut at the release
(specs/034: 122 of their in-loop deletions are a reaction's output edge). That is the distinction the solver's
carrier-loop and recycle rules try to make, and it supports the gene-expression exception of amendment 17. Next:
map each kept and broken loop onto our copies, and check case by case whether our network connects what they
kept and separates what they cut.

**Issue #303, the curators' cuts mapped onto our builds** (`bench/analysis/303/mpb_cuts_303.py`). 119 of their
in-loop deletions are a "reaction → entity" output in one of 24 pathways we build:

| where that output stands in our network | control g92b | LE92 |
|---|---|---|
| present, on no loop (our per-position copies already separate it) | 83 | 82 |
| absent (the output is written differently, or not there) | 18 | 18 |
| on a loop, the written node a pool state (solver balances it) | 7 | 5 |
| on a loop, a carrier-loop free form (solver's carrier rules) | 3 | 4 |
| on a loop, in no table | 8 | 10 |

So 70% of what they cut by hand our copies already separate (specs/034 found 86% on Release 97), and about half of
the rest is handed to a solver rule. The ten on a loop with nothing handling them (LE92):
- DSB Repair, 4: "BLM mediates dissolution of double Holliday junction", "Resolution of D-loops cleaved by
  MUS81:EME1…", "Resolution of Holliday junctions cleaved by GEN1…", "D-loop dissociation and strand annealing",
  each → p-S1981,Ac-K3016-ATM (active ATM released at the end of repair re-entering its start).
- TP53, 3: "CHEK1 / CHEK2 / PLK3 phosphorylates TP53" → p-S15,S20-TP53 tetramer.
- Mitotic G2, 2: "FOXM1 stimulates PLK1 transcription" → PLK1 and "FOXM1 stimulates CDC25A transcription" → CDC25A.
- RAF, 1: "Dissociation of RAS:RAF complex" → p-2S MAP2K dimers.

The Mitotic G2 pair qualifies the first reading: there the curators CUT a feedback through gene expression
(PLK1 activates FOXM1, FOXM1 induces PLK1), while they kept HOXB1's and GLI1's. So "expression feedback is kept"
is not a rule they applied uniformly. The TP53 three are in our worst pathway and are the next cases to trace.

**Issue #303, TP53: every hand edit the curators made** (39, named from Neo4j).

Correction to the list above: the three TP53 "cuts" (CHEK1 / CHEK2 / PLK3 phosphorylates TP53 → p-S15,S20-TP53
tetramer) are not cuts. Each is deleted into the tetramer's OR-decomposition node and added back straight to the
tetramer: a rewire. `mpb_cuts_303.py` does not yet pair a deletion with its replacement; its "on a loop, in no
table" count is an upper bound until it does.

What the curators actually did to TP53–MDM2:
- **Cut the feedback at transcription:** deleted "p-S15,S20-TP53 tetramer → TP53 stimulates MDM2 transcription"
  (and → "TP53 stimulates PRDM1 expression").
- **Wrote MDM2's action as a direct inhibition:** added `MDM2 dimer, MDM2:MDM4 ⊣ TP53 tetramer`, `p14ARF ⊣ MDM2
  dimer, MDM2:MDM4`, and `RNF34,RFFL ⊣ p-S15,S20-TP53 tetramer`.
- Removed component → complex edges (MDM2 and MDM4 into MDM2:MDM4; EP300, BRD7 and the acetylated tetramer into
  their complex; E2F7 / E2F8 into their dimers; TP53 monomer into the tetramer), so those complexes are single
  nodes that nothing assembles; added `PIP4K2 ⊣ PI5P` in place of the two inputs of that reaction.

So in the publication's TP53 network there is no TP53 → MDM2 → TP53 loop at all, and an MDM2 or ARF perturbation
reaches TP53's readouts through one added negative edge onto the tetramer the readouts follow. In ours the loop is
closed (since the sub-pathway diagrams were read), MDM2 acts only by binding and ubiquitination plus the pool
balance, our ubiquitin-pass depletion lands on the TP53 monomer (R-HSA-69488), not the tetramer, and every MDM2,
MDM4 and AKT perturbation reads no change or the 2.04× artefact. This is the first concrete, curator-made template
for TP53, our worst pathway (551 curator cases below the control). To test, not to assume: (a) the depletion edge
targeting the form the readouts follow, as theirs does; (b) what the TP53 cases do with the MDM2-transcription
feedback open, as theirs is. The feedback itself is real and drawn, so (b) is a measurement of what the solver
does with it, not a proposal to remove curated biology.

## Amendment 18 results (2026-12-01): `DS_POOL_SUPPLY_REACH=material` on LE92, and what the "2.04×" is

Arms `le92_mat_x`, `le92_mat_expx`, `le92_mat_korkut` against LE92 as scored in amendment 17. Only TP53 moves.

| axis | fixed | broken | net | accuracy |
|---|---|---|---|---|
| curator, 23,511 | 89 | 1 | +88 | 20,585 → 20,673 |
| curator held-out | 0 | 0 | 0 | 16,730 |
| experimental, 845 | 17 | 3 | +14 (p 0.003) | 592 → 606 |
| korkut, 10,448 | 0 | 60 | −60 | 8,454 → 8,394 |

Expectations: "TP53 gains more than 100 curator cases" FAILED (+88); "fewer than 30 calls change outside TP53"
held (0). Against the original control: curator 21,249 → 20,673 (TP53 147 / 468), experimental 643 → 606.

TP53 curator, correct of 51 (median fold) — LE92 | with `material` | control | expected:
MDM2 KO 0 (1.00) | 49 (3.14) | 50 (4.74) | UP — MDM2 OE 0 (1.00) | 0 (1.87) | 50 (0.42) | DOWN —
MDM4 KO 49 (2.05) | 49 (2.18) | 0 (0.56) | UP — MDM4 OE 0 (1.64) | 0 (1.44) | 50 (0.42) | DOWN —
AKT1 KO 49 (2.04) | 49 (2.20) | 1 (1.04) | UP — AKT1 OE 1 (2.02) | 1 (1.96) | 46 (0.67) | DOWN —
ATM KO 1 (1.31) | 1 (1.29) | 43 (0.18) | DOWN — CHEK2 KO 1 (1.67) | 1 (1.85) | 42 (0.29) | DOWN —
CDKN2A KO 8 (0.81) | 47 (0.93) | 51 (1.00) | none — CDKN2A OE 2 (3.14) | 2 (3.14) | 51 | none —
DAXX KO 1 (0.00) | 1 (0.00) | 51 | none — DAXX OE 1 (2.04) | 1 (2.16) | 51 | none.

**The 2.04× is the model's own resting state.** One solve per dose, TP53 on LE92 with `material`, the MDM2 gene
pinned:

| MDM2 gene | MDM2 | TP53 tetramer (the copy the readouts follow) | CDKN1A mRNA |
|---|---|---|---|
| 1.00× (exactly baseline) | 1.00 | 1.00 | 1.00 |
| 0.99× | 2.15 | 2.16 | 4.68 |
| 1.01× | 2.21 | 2.16 | 4.65 |
| 0.9× | 1.82 | 2.22 | 4.92 |
| 1.1× | 2.39 | 2.13 | 4.53 |
| 0.5× | 0.64 | 2.51 | 6.31 |
| 2× | 4.27 | 1.97 | 3.87 |
| 10× | 24.6 | 1.93 | 3.73 |
| 80× | 100 | 1.87 | 3.48 |

Every solve converges. The nominal baseline (every node at 1) is a fixed point of the closed TP53–MDM2 loop, but
an unstable one: a 1% nudge either way lands on a second, stable fixed point with TP53 at about 2.16× and MDM2 at
about 2.2×. Around THAT state the dose response has the right sign and is monotone: less MDM2, more TP53 (2.51 at
0.5×, 3.14 at knockout); more MDM2, less TP53 (1.97, 1.93, 1.87). The bench compares each perturbed solve with 1,
so every perturbation that touches the loop reads "about 2× UP" whichever way it pushes: MDM2 over-expression
1.87, AKT1 knockout 2.20 and over-expression 1.96, DAXX 2.16, ATM knockout 1.29. Measured against the stable state
instead: MDM2 knockout 3.14 / 2.16 = 1.45 (UP, right), MDM2 80× 1.87 / 2.16 = 0.86 (down, at the 0.85 cutoff).
The solver's switch detection reports 4 alternate states at the exact baseline and 3 elsewhere.

So this is not a wiring problem and not a rail: once the feedback is closed, "all nodes at 1" is not where the
model rests, and folds must be taken against the resting state the solver actually reaches. That is solver- and
bench-side work (a resting solve as the reference), to be registered on its own.

## Amendment 19 result (2026-12-01): the 1% reference fails as registered; a 1% dose decides 8% of curator calls

Arms on LE92 at `1ee769b5`, results under `builds/20261130-2232_d2b3ffc_le92_186/results/1ee769b5/`
(`le92_matref_x`, `le92_matref_expx`, `le92_matref_korkut`, `le92_ref_x`), each against the same server settings
under the default reference (`db64d3a4/le92_mat_*`, `88b30b12/le92_186x`). Paired counts over all case rows.

| axis | supply rule | default reference | `nudge` | fixed / broken |
|---|---|---|---|---|
| curator (24,100 rows) | default (control) | 20,894 | 19,981 | 450 / 1,363 |
| curator | `material` | 20,982 | 20,019 | 440 / 1,403 |
| experimental (849) | `material` | 606 | 482 | 38 / 162 |
| korkut (10,448 scored) | `material` | 8,394 | 8,605 | 247 / 36 |

Against the registered expectations:
- **TP53 gains: met.** Curator +162 with `material` (257 / 95) and +212 under the default supply rule (267 / 55);
  experimental 33 / 13; korkut 119 / 0. The control gain was not expected: TP53's baseline is unstable under the
  default supply rule too.
- **Control changes under 1% of curator calls: failed.** 1,897 of 24,100 calls change (7.9%). The registered weakness
  (a nudge tips a switch) was named for RAF and is far wider: PIP3 354 broken, DSB Repair 306, pluripotent stem
  cells 304, WNT 77, Mitotic G2 63, TGF-beta 34, PTK6 29. In PIP3 an ERBB2 pin at 0.99x reads the AKT readouts at
  0.169x, exactly the knockout's value, and 1.01x reads them at 83.5x, the over-expression's value: the answer has no
  dose response at all, so dividing by the nudged state cancels it.
- **korkut gains 211**, 116 / 36 of it in PIP3: the same cancellation, removing over-calls there. It is not evidence
  for the reference.
- Reference-solve convergence was not printed by this version of the bench (the tally was collected, not reported);
  the criterion is unread.

Reading. Two different things show as "a 1% dose moves the readout":
1. One resting state away from the nominal baseline (TP53-MDM2): both nudges land in the SAME state, and the dose
   response around it is ordered. The reference is the defect; folds against the nudged state are right.
2. A switch around the baseline (PIP3, the specs/136 loop): the two nudges land in OPPOSITE states. The baseline is
   the right reference; the calls are rails (specs/108), right or wrong by direction alone.

The nudge reference cannot tell them apart, so it is not usable as registered. What the control arm does measure:
on this build 7.9% of curator calls are already decided at a 1% dose, in line with specs/108's 8.0% of correct
held-out cases being rail-dependent at 0.5x / 2x.

## Amendment 20 result (2026-12-01): the two-sided reference moves only TP53, and gains there on every axis

Arms on LE92 at `6a7d5ea6` (`le92_matrest_x`, `le92_matrest_expx`, `le92_matrest_korkut`, `le92_rest_x`), under
`builds/20261130-2232_d2b3ffc_le92_186/results/6a7d5ea6/`. Post hoc to amendment 19 (the rule was written after
reading its cases). Curator counts are valid cases of 23,511.

| axis | supply rule | default reference | `resting` | fixed / broken |
|---|---|---|---|---|
| curator | default (control) | 20,585 | 20,698 | 168 / 55 |
| curator | `material` | 20,673 | 20,736 | 158 / 95 |
| experimental (849) | `material` | 606 | 616 | 22 / 12 |
| korkut (10,448 scored) | `material` | 8,394 | 8,513 | 119 / 0 |

Every changed call but two is in TP53 (one Mitotic G1 case on curator, one on experimental). PIP3, DSB Repair,
pluripotent stem cells, WNT and Mitotic G2 do not move: they are switches around the baseline (their 1% doses read
exactly the knockout / over-expression values, 0x and 100x), and the rule leaves them on the nominal baseline.

Against the registered expectations:
- TP53 curator more than +120 with `material`: **not met** (+62: 157 / 95). Experimental more than +15: **not met**
  (+9: 21 / 12). korkut more than +100: met (+119, 0 broken).
- PIP3 within 10 cases on every axis: met (0 on all three).
- Control calls changed under 700: met (238, all but one in TP53; control gains +113).
- Reference convergence within 2 points of the perturbed solves: **narrowly not met on curator** (3,368 of 3,450,
  97.6%, against 1,724 of 1,725, 99.9%); met on experimental (482 of 488 against 244 of 244). Both curator arms
  print the same reference counts.

What the breaks are (same in both curator arms and on experimental):
- MDM4 knockout, 49 curator cases expected UP: 2.05-2.18x under the default reference, 1.00-1.02x under `resting`.
  The earlier correct calls were the shift to the resting state and not an effect of MDM4; in the model as wired
  an MDM4 knockout does nothing to TP53.
- CDKN2A (p14ARF) knockout, 46 curator cases with `material` (6 without): reads DOWN (0.38-0.70x) where curators and
  experiments expect no change at these readouts.

Standing after this amendment, LE92 on the three axes (curator / experimental / korkut): as built 20,585 / 592 /
8,454; `material` + `resting` 20,736 / 616 / 8,513; the control build g92b (identity joins as built, default
reference) 21,249 / 643 / 8,469. The reference accounts for part of the gap the loop-free wiring opened in TP53, not
all of it, and it is a bench-side measurement: the served product still reports folds against the nominal baseline.

**The two TP53 break classes, traced (one solve each, LE92 + `material`, MDM4 gene R-HSA-349430 pinned at 0, 0.99,
1.01 and 80; every solve converges).** MDM4 knockout zeroes the MDM2:MDM4 heterodimer (R-HSA-6804932) and every
reaction that needs it, but the ligase the pathway uses is the curated set "MDM2 dimer, MDM2:MDM4" (R-HSA-6804745),
and its complex with TP53 (R-HSA-6804885, pooled over the two members) reads 26.9x at the knockout against 27.5x at
a 1% dose; free TP53 (R-HSA-69488) reads 0.459 against 0.463. The homodimer member carries the ligase alone, so the
knockout has no effect by the pathway's own annotation: the set says either dimer will do. This is the specs/101 T4
class (no structural rule reaches it); the curators' expectation that losing MDM4 raises TP53 needs the heterodimer
to be the more active ligase, which the set does not say. Over-expression does act (80x: free DYRK2 and JMY at
0.10x, PolyUb-TP53 0.28 -> 0.62). CDKN2A knockout reading DOWN is the mechanism as annotated (p14-ARF holds MDM2 in
the ternary complex R-HSA-6804999, so losing it frees the ligase); curators and experiments expect no change at
those readouts, an expectation about unstressed cells and not about the wiring. Neither is a generator defect.

Also seen in that trace and not yet explained: at the resting state the MDM2:TP53 complex pool sits at about 27x
and free TP53 at 0.46x, so the stable state of the closed loop is one with most TP53 bound.

## Where the loop-free build still trails the control, and whether those connections are biology (2026-12-01)

LE92 + `material` + `resting` against the control g92b on curator: 164 fixed, 677 broken; TP53 100 / 359, Mitotic G1
11 / 88, WNT 18 / 87, RUNX1 2 / 84. In the largest classes the curators expect no change at almost every readout,
the control predicts exactly 1.0 (no route), and LE92 routes the gene to the readout:

| perturbation | expected | control | LE92 | route in LE92 (all curated reactions) | reaches in the publication's network |
|---|---|---|---|---|---|
| DAXX KO, TP53 (51) | no change 51 | 1.0 at 51 | median 5e-06 | DAXX binds Ub-MDM2 and USP7 -> USP7 deubiquitinates MDM2 -> released USP7 -> catalyst of "USP7 deubiquitinates TP53" -> TP53 tetramer | no (dead end at the DAXX complex) |
| CDKN2A KO, TP53 (51) | no change 50 | 1.0 at 50 | median 0.43 | p14-ARF ternary complex -> "p14-ARF sequesters MDM2" -> TP53 tetramer | yes (CDKN2A -| MDM2 set -> TP53 tetramer) |
| SRC OE, RUNX1 (42) | no change 41 | 1.0 at 41 | median 0.14 | SRC phosphorylates RUNX1 -> PTPN11 dephosphorylates RUNX1 -> RUNX1 binds CBFB -> target genes | no (dead end at the dephosphorylated RUNX1) |
| MYC KO, Mitotic G1 (25) | no change 23, DOWN 2 | 1.0 at 24 | median 0.10; the 2 DOWN cases have no route | - | yes (MYC:MAX -> CDC25A -> cyclin E:CDK2) |

Reading (biology from the literature as recalled, to be confirmed with a curator):
- DAXX and SRC/PTPN11: the "no change" labels coincide with no route in the curators' own networks. Both
  connections are real biology (DAXX-USP7 stabilises MDM2; SRC-family phosphorylation of RUNX1 is inhibitory and
  SHP2 reverses it). LE92's SRC and PTPN11 directions fit that; its magnitude (0.009x at THBS1) is a rail. Its DAXX
  answer is the wrong sign for the biology (losing DAXX destabilises MDM2 and should raise TP53) and comes from an
  artefact: the only USP7 the TP53 deubiquitination reads is the copy released from the DAXX complex.
- CDKN2A: connected in the curators' network too, and still labelled no change; LE92's direction (less ARF, less
  TP53 activity) is the annotated mechanism.
- MYC: the two cases expected DOWN are a route LE92 lacks and the publication's network has.

## Accuracy three ways: marking no-change cases that have a route (Adam, 2026-12-01)

Adam: mark the cases that logically or biologically should be connected but are not according to the curators, so a
percentage can be stated under the belief that they are connected. Two layers, raw kept as the headline
(`bench/analysis/186/marked_186.py`, pinned by `bench/test_marked_186.py`):

- **Objective.** `specs/080-no-path-audit/db_reach.py` on Release 98: of 14,321 curator cases expecting no change,
  2,923 have a route from the gene to the readout in the pathway's own reactions (strict reading, v5). Largest:
  DSB Repair 596, RUNX1 456, TP53 254, IFN-gamma 142, IFN alpha/beta 98, BER 92. In the 10 publication pathways,
  488 no-change cases have a database route and 304 of those have none in the publication's network. A route does
  not mean a change is expected (most of these the model also calls no change); the mark only says the label is
  not explained by the pathway as annotated.
- **Reviewed.** `bench/analysis/186/reviewed_connections.tsv`: DAXX and CDKN2A in TP53, SRC and PTPN11 in RUNX1, each
  with a proposed direction and its reactions. All four rows are `proposed` (written from the literature as recalled);
  only a curator sets `confirmed` or `struck`. 362 labels would move.

| build | raw | marked cases set aside (20,588 left) | proposed rows re-labelled | confirmed rows only |
|---|---|---|---|---|
| control g92b | 21,249 (90.4%) | 18,918 (91.9%) | 20,887 (88.8%) | = raw |
| LE92 as built | 20,585 (87.6%) | 18,524 (90.0%) | 20,668 (87.9%) | = raw |
| LE92 + material + resting | 20,736 (88.2%) | 18,678 (90.7%) | 20,829 (88.6%) | = raw |

Setting the marked cases aside narrows the gap between the control and the best LE92 arm from 2.2 points to 1.2;
under the proposed re-labelling it is 0.2 points, because the control scores those 362 cases by predicting exactly
1.0 with no route.

## Amendment 21 result (2026-12-01): the carrier rule over every release copy removes the TP53 instability

Arms on LE92 at `249dbebe` (`le92_matcr_x`, `le92_matcr_expx`, `le92_matcr_korkut`, `le92_cr_x`), default
reference, against LE92 as built. Curator counts are valid cases of 23,511.

| arm | curator | experimental (849) | korkut (10,448) |
|---|---|---|---|
| LE92 as built (amendment 17) | 20,585 | 592 | 8,454 |
| + `material` (18) | 20,673 | 606 | 8,394 |
| + `material` + `resting` reference (20) | 20,736 | 616 | 8,513 |
| + `DS_CYCLE_CARRIER_RELEASE=reaction` alone | 20,716 (237 / 106) | - | - |
| + `material` + `reaction` (21) | **20,804** (329 / 110) | **619** (38 / 11) | 8,501 (107 / 60) |
| control g92b | 21,249 | 643 | 8,469 |

Against the registered expectations: TP53 more than +200 curator over LE92 as built and more than amendment 20:
met (+219). Fewer than 50 calls changed outside TP53: met (none, on all three axes). Experimental and korkut not
below LE92 as built: met. The DAXX class stays wrong: met (below). Convergence: 1,724 of 1,725 curator solves, 244 of
244 experimental, as before.

TP53 under the arm (51 readouts each): MDM2 knockout UP at 46 (median 2.00x), MDM2 over-expression DOWN at 46
(0.24x), MDM4 knockout UP at 43 (1.34x), MDM4 over-expression DOWN at 46 (0.20x): all four as curators expect, and
without a reference correction. Still wrong: AKT1 and AKT2 knockout read no change (1.03x; expected UP at 48; 92
cases were "right" in LE92 only through the 2x resting-state shift, as MDM4 was); DAXX reads DOWN in BOTH
directions (0.45x knockout, 0.35x over-expression: not monotone, untraced); CDKN2A reads the annotated mechanism
(0.36x / 2.99x) against a no-change label.

Three ways (marked_186.py): raw 88.5%, routed no-change cases set aside 91.0% (control 91.9%), proposed reviewed
rows 89.1% (control 88.8%).

So the unstable resting state of amendments 18-20 was not a property of the closed TP53-MDM2 loop as such: it was
USP7, the carrier of the MDM2 ubiquitination pool, reading its own release through a variant copy of the release
reaction that `pool_carriers.csv` does not list (the specs/072 case, which the diagram hand-off made live). The
generator-side fix is to list every variant copy of a release reaction; the solver-side setting does the same thing
and is the measured arm. The resting reference of amendment 20 is not needed for TP53 once this is on.

**AKT1 knockout in TP53 under amendment 21, traced (one solve each way).** The knockout zeroes AKT1's own copy of
"AKT phosphorylates MDM2" (R-HSA-198599), but the catalyst is the curated AKT1/AKT2/AKT3 set and the other members'
copies carry on: p-MDM2 (R-HSA-198638) reads 0.885x, nuclear MDM2 (R-HSA-6793669) 0.93x, and the TP53 targets 1.03x.
Over-expression acts (p-MDM2 2.9x, targets 0.77x, DOWN at 40 of 51). The second arm, AKT -| "KAT6A and PML bind
TP53", does respond (the acetylated TP53 complex reads 16.9x at knockout) but does not reach the scored readouts.
So "no change" for a single-isoform knockout is the set's any-member reading, the same class as MDM4 through the
MDM2 dimer set (specs/101 T4); the 92 cases LE92 had right came from the USP7 instability. A reviewed-table
candidate (do curators mean AKT as one activity?), not a generator defect.

**DAXX in TP53 under amendment 21, traced (knockout and 80x, one solve each).** USP7 now rests at 1.00 in both.
Over-expression: "USP7 deubiquitinates MDM2" rises, "MDM2 binds TP53" reads 6.1x and the TP53 targets fall (0.35x):
the expected direction. Knockout: the deubiquitinated dimers (R-HSA-6804933, R-HSA-6804936) read 0, so "MDM2
homodimers auto-ubiquitinate" (R-HSA-6804942) reads 0, and the ubiquitin pass's depletion edge from that reaction
onto free MDM2 (R-HSA-6793669) is released: free MDM2 reads 7.76x, the ligase set pool 3.88x, "MDM2 binds TP53"
1.32x, and the targets fall (0.45x). In the cell the knockout loses MDM2 (ubiquitinated MDM2 is degraded unless
USP7 rescues it) and TP53 rises. The network has no step that removes ubiquitinated MDM2: the pool conserves MDM2
between its ubiquitinated and deubiquitinated states, and the only loss drawn is the depletion edge on the free
form, which a stopped cycle switches off. A ubiquitin-pass defect of the specs/057 / 089 family (which form the
depletion should act on), not a connection defect; not fixed here.

**The WNT inversion traced (LE92 under amendment 21; APC pinned at 0, 0.5, 2).** Every one of the 155 beta-catenin
readout nodes reads 0 at APC 0.5x and 100x at APC 2x. The cause is a fully curated cycle that the hand-offs now
close: TCF/LEF:TLE:HDAC1 -> "Beta-catenin displaces TLE:HDAC1 from TCF/LEF" (R-HSA-3299569) -> TCF/LEF:CTNNB1 ->
BCL9/PYGO (R-HSA-201712) -> MLL2/SET1 recruitment (R-HSA-3364014) -> "APC promotes disassembly of beta-catenin
transactivation complex" (R-HSA-3364042) -> TCF/LEF:CTNNB1:APC:CTBP:BTRC -> "beta-catenin is replaced by repression
complexes at the promoter" (R-HSA-3361751) -> TCF/LEF:TLE:HDAC1. The reaction's wiring is identical in the control
build and matches Neo4j (inputs, outputs, `precedingEvent` 3364014 -> 3364042 -> 3361751); in the control the
TLE-bound complex made by the last step was a separate copy from the starting one, so the chain was open.
Closed, it is iterated as a positive loop with APC as an AND input of one step: any APC below 1 empties it and any
APC above 1 rails it, so APC reads as an activator of the complex it disassembles.

What it is: TCF/LEF on the promoter cycling between a repressor-bound and a beta-catenin-bound state. TCF/LEF is
conserved round the cycle and has no free form, and its modification signature never changes, so `find_pools`
does not see a pool (one signature) and no carrier-loop row is written (no free form). Solved as a conserved pool
whose states are the partner complexes, APC would drive the beta-catenin-bound state back to the repressor-bound
one and an APC knockout would leave TCF/LEF beta-catenin-bound: UP, as curators expect. That is a new pool type
(states told apart by partners, not modifications) and a generator feature of its own; not built here.

## Amendment 22 result (2026-12-01): the generator-side release-copy rule reproduces amendment 21 call for call

LR92 (`20261201-2221_e6910a6_lr92_186`, generator `loop-free-186` at `e6910a6`, `LNG_POOL_RELEASE_COPIES=1`) with
`DS_POOL_SUPPLY_REACH=material` and the default `DS_CYCLE_CARRIER_RELEASE=listed`, at `220a3024`, against the
amendment 21 arms on LE92: curator 20,804 = 20,804, experimental 619 = 619, korkut 8,501 = 8,501, and no predicted
class differs in any pathway on any axis, RAF included (its carrier table grew from 48 to 192 rows and no call
moved). All three expectations met. The solver setting is not needed on a build made with the flag.

**How common the WNT class is (`bench/analysis/186/whatif/conserved_core_cycles.py`, LR92).** Material cycles
(input / output edges) round which some protein leaf is in every entity node, taking the shortest cycle through
each node: 520 distinct cycles across the 92 pathways (301 in the control build). 491 have a pool state, carrier
or carrier-loop free form on them. **29 have none**, in 15 pathways: Rho GTPase signalling 8, DNA Repair 3 (10
reactions long; the same cycle shows in its two sub-pathways), Class I MHC 2, Mitotic G2 2, Fanconi 2, Neddylation-
containing pathways with a ubiquitin core 2 each, WNT 2 (the TCF/LEF promoter cycle, 5 reactions), and one each in
seven more. Several have ubiquitin as the conserved leaf and are a different case. So a partner-exchange pool is a
targeted feature (at most 15 pathways), not a broad one.

## Amendment 23 result (2026-12-02): the sole-producer hand-off restores the WNT release pool; mixed elsewhere

LS92 (`20261201-2326_a79595c_ls92_186`, generator `loop-free-186` at `a79595c`) with
`DS_POOL_SUPPLY_REACH=material`, at `2fbc0826`, against LR92 (amendment 22). The curator arm had to be re-run with
`DS_RNA_TWIN=off` (`ls92_mat_xr`): on this build no solve adds an RNA supply edge, so the bench's guard refuses
the default; its totals are identical to the refused run's (20,837).

| axis | LR92 | LS92 | fixed / broken | where |
|---|---|---|---|---|
| curator (23,511) | 20,804 | 20,837 | 74 / 41 | WNT 50 / 7, TP53 16 / 7, RUNX1 5 / 14, apoptosis 0 / 8, checkpoints 1 / 4, DDX58 2 / 0, CD28 0 / 1 |
| experimental (849) | 619 | 624 | 5 / 0 | WNT |
| korkut (10,448) | 8,501 | 8,484 | 11 / 28 | TP53 11 / 0, RAF 0 / 18, CD28 0 / 10 |

Build: 226 merges in 29 pathways (complexes 99, unmodified proteins 74, modified proteins 47, non-protein 6;
largest: Chromatin modifying enzymes 51, WNT 25, DDX58/IFIH1 25, Rho GTPases 21, L1CAM 14, DNA Repair 13, Hedgehog
12). Loops: nodes on loops of 21-50 unchanged at 879, none over 50, longest 40; only WNT (longest 14 -> 17) and
Chromatin modifying enzymes (4 -> 7) grow. Convergence 1,722 of 1,725 curator solves (LR92 1,724).

Against the registered expectations: WNT regains more than 50 and loses at most 10: 50 regained, 7 lost (at the
line, not over it). No pathway loses more than 15 curator cases: met (RUNX1 14). Loops: met. Fidelity check
(`fidelity_186.py`) not yet re-run on LS92. The three largest movers:
- WNT: APC and AMER1 in both directions return (the release pool, 141 rows as in the control).
- RUNX1 (5 / 14): SRC and PTPN11 now read a change in BOTH directions where curators expect none (the amendment-21
  table had them wrong one way only); merged there: RUNX1 (R-HSA-8865295) and RUNX1:CBFB, i.e. the dephosphorylated
  RUNX1 that PTPN11 makes is now the RUNX1 that binds CBFB. These are the cases marked as a label question.
- korkut RAF (0 / 18) and CD28 (0 / 10): untraced. RAF: JAK inhibition now reads MEK and MAPK DOWN (measured: no
  change) after RAF1, BRAF, ARAF, MAPK1 and MAPK3 starting copies became the copies one reaction makes. CD28: SRC
  inhibition now reads total AKT UP after AKT1/2/3 starting copies became made copies. Both are a protein's
  starting stock replaced by a recycled copy, which is not the WNT case (an intermediate complex only the pathway
  makes); the rule as registered does not tell them apart.

Standing (curator / experimental / korkut): control g92b 21,249 / 643 / 8,469; LE92 as built 20,585 / 592 / 8,454;
LS92 + `material` 20,837 / 624 / 8,484. Three ways for LS92: raw 88.6% (20,837), routed no-change cases set aside 91.3%
(18,802 of 20,588; control 91.9%), proposed reviewed rows 89.3% (21,006; control 88.8%).

## Amendment 24 result (2026-12-02): the hand-off for complexes only keeps the gains and drops the losses

LC92 (`20261202-0050_a9eb677_lc92_186`, generator `loop-free-186` at `a9eb677`) with `DS_POOL_SUPPLY_REACH=material`,
at `bca369b3`. 93 merges in 15 pathways (LS92: 226 in 29), no free ubiquitin; WNT release pool 141 rows. Post hoc
to amendment 23's korkut losses.

| axis | LR92 (no hand-off rule) | LS92 (all entities) | LC92 (complexes) | LC92 against LR92 |
|---|---|---|---|---|
| curator (23,511) | 20,804 | 20,837 | **20,849** | 73 / 28: WNT 50 / 7, TP53 16 / 7, RUNX1 5 / 14, DDX58 2 / 0 |
| experimental (849) | 619 | 624 | **624** | 5 / 0, WNT |
| korkut (10,448) | 8,501 | 8,484 | **8,512** | 11 / 0, TP53 |

Against the registered expectations: WNT at least +40 curator net and +5 experimental: met (+43, +5). korkut RAF
and CD28 back to LR92's calls: met exactly (all 18 and all 10; the rule was written from those cases). RUNX1 back
towards LR92: **not met** (still 5 / 14; the RUNX1:CBFB complex merge is what moves SRC and PTPN11, the cases on the
reviewed table). No pathway loses more than 15 against LR92: met. Against LS92 the curator axis gains 13 and loses
1 (apoptosis 8, checkpoints 4 / 1, CD28 1): the protein merges it no longer makes.

Fidelity (`fidelity_186.py`, LC92 against LR92): edges not in the database 262 = 262 (the supplement's), reactions
4,976 and participants 19,548 all present, `precedingEvent` hand-offs unjoined 2 = 2, drawn links unjoined 5 = 5;
joins with no curated link 187 -> 238, the 51 new sole-producer hand-offs (the candidate curation gaps;
`~/deltasignal-catalogs/analysis/186/fidelity_lc92.failures.tsv`). Loops for the complex-only build were not
re-measured; LS92, which makes a superset of these merges, left nodes on loops over 20 unchanged.

Three ways: raw 88.7% (20,849), routed no-change cases set aside 91.4% (18,811 of 20,588; control 91.9%),
proposed reviewed rows 89.4% (21,018; control 88.8%).

Standing (curator / experimental / korkut): control g92b 21,249 / 643 / 8,469; LE92 as built 20,585 / 592 / 8,454;
LC92 + `material` 20,849 / 624 / 8,512.

**Mitotic G1 against the control, and a correction (2026-12-02).** LC92 scores 593 of 850 in Mitotic G1 against the
control's 671; 62 of the 78 lost cases are MYC and MAX in both directions. The earlier note that MYC "has no route"
in the loop-free build was wrong: that route search read `logic_network.csv` without the boundary file, and the
MYC -> MYC:MAX step is a boundary `assembly` edge. The chain MYC:MAX -> CDC25A transcription -> CDC25A -> cyclin
E:CDK2 is edge for edge the same in both builds. The difference is downstream: in LC92 a MYC knockout lowers the
E2F target genes (CCNE1, DHFR, PCNA, POLA1, ORC1, CDT1, CDC6, CDC45, CDK1, CCNA1, TK1, TYMS, RRM2: 0.01-0.10x) where
the control and the curators have 1.00 at every one of them. That is the annotated biology carried through (CDC25A
activates cyclin E:CDK2, which phosphorylates RB1 and frees E2F), at a magnitude that is the depletion floor
rather than a measured fold; the control reads no change because the freed E2F there is not the E2F at the
target promoters. Added to `reviewed_connections.tsv` as proposed rows (MYC and MAX: knockout DOWN, over-expression
UP at the readouts the gene reaches). Only 12 more labels move (374 in all): most of these readouts are not in
the marked set, because the database-route test (strict reading) does not follow E2F from the RB1 complex to the
promoters either. Three ways with the six proposed rows: control raw 90.4% / set aside 91.9% / proposed 88.8%
(20,875); LC92 88.7% / 91.4% / 89.4% (21,018).

## Two proposed corrections withdrawn: the experiments side with the curators on DAXX and CDKN2A (2026-12-02)

Where LC92 trails the control on the experimental axis (624 against 643): TP53 14 / 25, WNT 3 / 9, S Phase 0 / 2,
Mitotic G1 4 / 4. TP53's 25 are DAXX (12) and CDKN2A (9) first. That is direct evidence on two rows of
`reviewed_connections.tsv`, which had been written from the literature as recalled:

| perturbation (TP53) | experiments | curators' label at the same readouts | proposed | LC92 |
|---|---|---|---|---|
| DAXX knockout (6) | no change 6 | no change 6 | UP | DOWN 6 |
| DAXX over-expression (9) | no change 6, DOWN 2, UP 1 | no change 9 | DOWN | DOWN 9 |
| CDKN2A knockout (10) | DOWN 4, no change 5, UP 1 | no change 9, UP 1 | DOWN | DOWN 8, UP 2 |
| CDKN2A over-expression (11) | DOWN 4, no change 4, UP 3 | no change 10, DOWN 1 | UP | UP 8, DOWN 3 |

The DAXX proposal matches 2 of 15 experimental cases and the curators' label 12; the CDKN2A proposal 7 of 21 and
the curators' about 11. Both rows are **withdrawn** (a new status: taken back by their author; `marked_186.py`
ignores it). The connection being annotated does not make the change real at these readouts in these cells: the
"no change" labels here were information, not only reach. For MYC in Mitotic G1 the experiments are split (knockout:
DOWN 4, no change 3, UP 1; the proposal matches 5 of 10 cases, the curators 4), so that row stays proposed; SRC,
PTPN11 and MAX have no experimental cases.

Three ways with the four remaining proposed rows (172 labels): control raw 90.4% / set aside 91.9% / proposed 89.6%
(21,077); LC92 88.7% / 91.4% / 88.8% (20,871). The control is ahead under every reading. What this says about LC92:
along curated routes it makes change calls the experiments do not see (DAXX, CDKN2A in TP53), the same over-calling
the korkut axis has always shown, now on gene perturbations too.

## The deficit against the control is six perturbed genes on three routes (2026-12-04)

LC92 against the control on curator, valid cases. Change calls: control 8,602 (960 wrong), LC92 8,908 (1,295
wrong): 306 more calls, 335 more wrong ones. Of the 530 cases the control has right and LC92 wrong, 408 are a
change called where none is expected (strong, 2-99x or 0.011-0.5x: 264; mild, within 2x: 85; at the floor or
ceiling: 59) and 103 are no change where one is expected (mostly AKT1 / AKT2 knockout in TP53). The earlier
statement that the deficit sits "at railed magnitudes" was wrong for the bulk: 59 of 408.

By perturbed gene, 360 of the 408: DAXX 102 and CDKN2A 100 (TP53), PTPN11 48 and SRC 48 (RUNX1), MAX 31 and MYC 31
(Mitotic G1). The remaining 48 are 23 genes, mostly three cases each in DSB Repair. So the loop-free wiring's whole
deficit is three connections, each traced above: DAXX and CDKN2A into TP53 (experiments: no change), the SRC / PTPN11
phosphorylation cycle into the RUNX1 that binds CBFB (no experimental cases), and MYC:MAX through CDC25A and RB1 to
the E2F targets (experiments split).

**CDKN2A in TP53 traced on LC92 (dose series 0, 0.5, 2, 80; all converge).** The TP53 tetramer (R-HSA-3209194, one
copy) reads 0.36 / 0.74 / 1.34 / 2.99: monotone and strong. It has four producers: "TP53 forms homotetramers", "USP7
deubiquitinates TP53", and two variant copies of "p14-ARF sequesters MDM2" (R-HSA-6804996), which releases the
tetramer from the ternary complex. The tetramer is a state of a pool (`pool2`): PolyUb-TP53 tetramer is marked as
the BASE (resting) state, the TP53 tetramer as the other state, the MDM2:TP53 complex as the intermediate. With the
ubiquitinated form as the resting state, the free tetramer is the minor share and any change in the release or the
ubiquitination flux moves it by a large factor: that is why p14-ARF, DAXX and MDM2 all read strongly here, and it
is the "resting state with most TP53 bound" seen under amendment 21. Whether the base is oriented the right way
round is the open question: with the free tetramer as the resting state, CDKN2A and DAXX would read close to no
change (as the experiments have it), and an MDM2 knockout could raise TP53 only slightly (the experiments have UP).

RUNX1 for comparison: the SRC / PTPN11 cycle IS a pool there (`pool1`), with the dephosphorylated RUNX1
(R-HSA-8865295, the form that binds CBFB) as its base and the SRC and PTPN11 complexes as intermediates, so SRC
over-expression lowering RUNX1:CBFB is the cycle balance working as designed.

**The other orientation of the TP53 pool, tried on a scratch copy: worse (2026-12-04).** One pathway, 36 solves
per arm, direct solves scored with a plain mean over the readout nodes; on the build as built that scoring equals
the bench's call in all 1,836 curator and 257 experimental TP53 cases, so the comparison is like for like. With the
free TP53 tetramer as `pool2`'s resting state instead of PolyUb-TP53:

| TP53 cases | as built | base flipped |
|---|---|---|
| curator (1,836) | 1,431 | 1,336 |
| experimental (257) | 165 | 146 |
| not converged (of 36 solves) | 0 | 4 |

It gains what was predicted (CDKN2A over-expression 1 -> 50 of 51, CHEK2 knockout 11 -> 39) and loses more: MDM2
knockout 51 -> 2 of 51 (experimental 13 -> 1 of 14), MDM4 knockout 47 -> 2, AKT1 over-expression 44 -> 2, ATM
knockout 51 -> 41. DAXX stays wrong either way (0 -> 7 and 6 of 51). The generator's orientation is the better
one; the strong CDKN2A and DAXX responses are the price of the same lever that gets MDM2 and MDM4 right. Not
registered, not pursued. Scratch files: `~/deltasignal-catalogs/analysis/186/whatif_tp53_base_v2/`.

## Amendment 25 result (2026-12-04): the entity-own depletion rule gains on every axis; one expectation not met

LC92 with `DS_POOL_SUPPLY_REACH=material` and `DS_DEPLETION_OWN_PRODUCT=suppress_only_entity`, at `e1a4ec75`
(`lc92_ent_x`, `lc92_ent_expx`, `lc92_ent_korkut`), against the amendment 24 arms (default `suppress_only_source`).

| axis | default | entity rule | fixed / broken | where |
|---|---|---|---|---|
| curator (23,511) | 20,849 | **20,871** | 79 / 57 | TP53 50 / 35, RUNX2 20 / 0, EGFR 4 / 15, MET 0 / 5, Hedgehog 2 / 2, checkpoints 2 / 0, Fanconi 1 / 0 |
| experimental (849) | 624 | **627** | 5 / 2 | TP53 (DAXX knockout 5; BRCA1 knockout 2) |
| korkut (10,448) | 8,512 | **8,547** | 55 / 20 | RUNX3 55 / 0, TP53 0 / 20 |

Convergence 1,723 of 1,725 curator solves (default 1,724).

Against the registered expectations (TP53's own gain is not a test; it prompted the arm):
- outside TP53, curator fixed at least broken: met (29 / 22);
- no pathway loses more than 10: **not met**, EGFR 4 / 15 (CBL, EPS15 and SH3GL1 knockouts: CBL-family regulators
  that were right through a de-repression, the specs/057 pattern), MET 0 / 5 (CBL);
- TGF-beta does not lose: met (no call moves there);
- experimental does not fall and no MDM2 knockout call changes in any pathway: met;
- korkut within 20: exceeded upward (+35), and concentrated: all 55 fixed cases are one pathway (RUNX3), with 20
  broken in TP53.

Inside TP53 the trade is DAXX knockout +47 (experiments agree, 5 of 6) against BRCA1 knockout -27 and CHEK2
knockout -8 on curator, and 20 korkut cases. Untraced: BRCA1 and the korkut TP53 losses, the RUNX3 and RUNX2
(ESR1) gains.

Standing (curator / experimental / korkut): control g92b 21,249 / 643 / 8,469; LC92 + `material` 20,849 / 624 /
8,512; LC92 + `material` + entity rule 20,871 / 627 / 8,547.

**Amendment 25's moved cases read (2026-12-04): the rule is too blunt; not recommended.**
- korkut RUNX3, all 55: MDM2 inhibition. Under the default, losing MDM2 de-represses RUNX3 through the ubiquitin
  pass's depletion and BIM, p21 and SMAD3 read about 10x UP and c-Myc 0.1x; measured: no change. Under the entity
  rule the MDM2:RUNX3 depleter cannot de-repress, so nothing moves. The "gain" is a ligase inhibitor no longer
  raising its substrate, which is the biology removed, not corrected.
- curator EGFR and MET, CBL / EPS15 / SH3GL1 knockouts (expected UP): 10-100x under the default, exactly 1.00 under
  the rule. The same thing seen from the side where the labels have it: a ligase knockout should raise its
  substrate (the specs/057 and specs/060 losses again).
- TP53: BRCA1 knockout (26 of 27) moves from 0.770 to 0.854 across the 0.85 cutoff, and the 20 korkut p21 cases
  from 1.085 to 1.165 across 1.15: threshold crossings, not a mechanism. RUNX2 ESR1 knockout (20) is a real move
  (0.87 / 0.93 -> 0.50 / 0.75, expected DOWN), untraced.
So the rule fixes DAXX by forbidding every de-repression through a complex that contains its target, which also
forbids "knock out the ligase, the substrate rises". DAXX needs something narrower: there the depleter fell because
its own pool emptied into another state, not because the ligase was removed. Not adopted; the default stays.

**A narrower DAXX rule would be a one-edge patch (2026-12-04).** The edge behind the DAXX knockout is an
auto-ubiquitination drawn as depletion: the MDM2 dimer (R-HSA-6804933) depleting free MDM2 (R-HSA-6793669), with the
MDM2:MDM4 dimer as its second copy. Counted over LC92's 513 depletion edges: 171 have a depleter that is both an
input and a catalyst of a reaction (the usual ligase:substrate complex, the class amendment 25 hit), but exactly
ONE has a depleter made only of the protein it depletes, and it is this one. A rule written for it ("a homo-oligomer
does not deplete its own monomer; the pool's state change already is the loss") would move a single edge in a single
pathway, so it cannot be tested anywhere else and is not registered. DAXX stays a recorded error with a known
mechanism.

## Where the drop against the control comes from: drawn links without a `precedingEvent` (2026-12-04)

Adam: the percentage goes down a few points with the loop-free build; look at the difference between the test and
the control and trace why it now fails; perhaps the rule needs relaxing. Every curator case that differs between
the control g92b and LC92 (+ `material`), classified by whether each network has a route from the pinned gene to
the readout (logic network + boundary edges):

| count | outcome | expected | control | LC92 |
|---|---|---|---|---|
| 404 | lost | no change | no route | route |
| 95 | lost | a change | route | route |
| 27 | lost | a change | route | no route (WNT TCF7L2 17, beta-cell NOTCH1 4, S Phase MYC / MAX 6) |
| 4 | lost | no change | route | route |
| 62 + 32 + 29 + 7 | gained | | | |

So the test is not failing by being less connected (27 cases); it fails by being MORE connected (404). For 390 of
those 404 the first hand-off on the route that the control does not make is:

| cases | pathway | hand-off (maker -> entity -> reader) |
|---|---|---|
| 94 + 2 | RUNX1 | PTPN11 dephosphorylates RUNX1 -> RUNX1 -> CBFB binds RUNX1 (PML binds RUNX1) |
| 84 + 12 | TP53 | p14ARF sequesters MDM2 -> TP53 tetramer -> ATM phosphorylates TP53 at S15 (and target-gene bindings) |
| 82 + 4 | TP53 | USP7 deubiquitinates TP53 -> TP53 tetramer -> ATM phosphorylates TP53 at S15 |
| 62 + 3 | Mitotic G1 | CAK phosphorylates cyclin E:CDK2 -> cyclin E:p-T160-CDK2 -> RB1 binds and inhibits E2F1/2/3:DP1/2 |
| 24 + 2 | DSB Repair | XRCC4:LIG4 ligates DSB ends -> XRCC5:XRCC6 -> association of Ku with DSB ends |

None of the 390 has a `precedingEvent` between maker and reader in Reactome (0 of 390), and none is on the
fidelity check's list of joins with no link at all: they are DRAWN links, a product and a reactant sharing one
glyph in a (sub-pathway) diagram. This is where the record already shows the drop: control 21,249 -> D92 21,163 ->
F92 21,016 -> S92 20,573 (sub-pathway diagrams switched on, experimental 643 -> 596); the loop-free, carrier and
hand-off rules since then recovered 276 curator cases and 28 experimental (LC92: 20,849 / 624). Including single
entities in the hand-off rule was amendment 23 (LS92): curator 20,837, korkut -28 against LC92.

Reading: a drawn link asserts less than a `precedingEvent`. One TP53-tetramer glyph is the product of three
reactions and the reactant of a dozen; following it makes every maker a supplier of every reader. The candidate
rule to test is a restriction, not a relaxation: a drawn link with no `precedingEvent` joins only when the entity
has a single maker in the pathway (then there is nothing else it could be). To be registered before it is built.

## Amendment 26 result (2026-12-04): the multi-maker restriction recovers half the gap and cuts real hand-offs too

LM92 (`20261204-1434_6782e80_lm92_186`, generator `loop-free-186` at `6782e80`) with `DS_POOL_SUPPLY_REACH=material`
(curator and experimental also `DS_RNA_TWIN=off`), at `fcaceba1`, runs `lm92_m2_*` (the first runs were stopped by
the machine for memory and left empty result folders `lm92_mat_*`). 589 drawn pairs are not followed, in 55 pathway
builds; WNT's release pool is intact; TP53 has 3 pools (5 in LC92).

| axis | control | LC92 | LM92 | LM92 against LC92 |
|---|---|---|---|---|
| curator (23,511) | 21,249 | 20,849 | **21,034** | 383 / 198: TP53 193 / 66, RUNX1 125 / 3, Mitotic G1 41 / 3, apoptosis 0 / 28, Mitotic G2 6 / 18, HDR 0 / 18, DSB Repair 1 / 14, MET 0 / 12, PTK6 0 / 10 |
| experimental (849) | 643 | 624 | **630** | 24 / 18: TP53 21 / 16, Mitotic G1 3 / 0, HDR 0 / 2 |
| korkut (10,448) | 8,469 | 8,512 | 8,480 | 1 / 33: Mitotic G1 0 / 33 |

Convergence 1,721 of 1,725 curator solves (LC92 1,724).

Against the registered expectations: at least 250 of the 404 return: met in size (TP53, RUNX1 and Mitotic G1 fix 359).
TP53-MDM2 and WNT survive: MDM2 does (knockout 51 of 51, over-expression 47), WNT does not move, but **MDM4
knockout falls from 47 to 0 of 51** and ATM knockout from 51 to 44. Experimental not below 624: met (630). korkut
within 30: narrowly not met (-32, all Mitotic G1). In TP53: CDKN2A 1 -> 51 of 51 both ways, DAXX over-expression
0 -> 48, DAXX knockout 0 -> 6.

The new losses (apoptosis, Mitotic G2, HDR, DSB Repair, MET, PTK6: 100 cases) are pathways where a pair drawn
through a several-maker glyph with no `precedingEvent` WAS the hand-off. So "several makers" is a proxy that is
right about returns (p14-ARF, USP7, PTPN11 giving back what was diverted) and wrong about forward steps that happen
to share a glyph. Three ways: raw 89.5%, routed no-change cases set aside, proposed rows: see marked_186.py output
in the commit message. Not adopted; it is the measurement that motivates telling returns from forward steps by what
the reactions are, not by counting makers.

## What the dropped drawn hand-offs are, by what the reactions do (2026-12-04)

Adam: reason over the pathway biology for why parts should be connected or not, until a heuristic is found or shown
not to exist. The 593 (maker, entity, reader) hand-offs that amendment 26 dropped (drawn through a glyph with
several makers, no `precedingEvent`), classified from Reactome's own participants and form profiles
(`drawn_handoffs_without_preceding_event.tsv` in this folder):

| count | what the maker does to the entity |
|---|---|
| 368 | RETURN to where it started: releases it from a larger complex (or removes a modification), and the entity is itself upstream of that maker in the pathway (bind -> ... -> release) |
| 57 | FIRST release: releases it from a complex it was not upstream of (held there from the start) |
| 158 | FORWARD: makes a new form (adds a modification, assembles) |
| 10 | no protein |

The reactions behind LC92's false calls classify as expected: "p14ARF sequesters MDM2", "USP7 deubiquitinates TP53
and counteracts MDM2", "PTPN11 dephosphorylates RUNX1" are all returns to where the entity started. So the class
is identifiable from the database.

It does not separate right from wrong, though. The pathways amendment 26 broke are the same class:
"Dissociation of Caspase-3 / Caspase-7 from DIABLO:XIAP:Caspase" -> caspase -> "XIAP binds CASP3 / CASP7", and
"Dissociation of DIABLO:XIAP from the apoptosome" -> apoptosome -> procaspase cleavage (apoptosis, 11 of 11
returns); AURKA / PLK1 / BORA in Mitotic G2; 88 of 89 in PTK6. Biologically these are one motif: an active entity
held by an inhibitor and freed by a displacer (XIAP / caspase / DIABLO; MDM2 / TP53 / p14-ARF). In apoptosis the
release is the signal and the curators expect the change; in TP53 the curators expect none for p14-ARF (their own
network has p14-ARF inhibiting MDM2) and the experiments are split (knockout: DOWN 4, none 5, UP 1; over-expression:
UP 3, none 4, DOWN 4).

So for this motif no connection rule can satisfy both sets of labels: the wiring is the same, and the answer turns
on how much of the entity the inhibitor holds at rest and whether the displacer is present at rest. Reactome records
neither. What remains decidable from the pathway is the form of the model for the motif (a bounded exchange between
a free and a held state, not a second source), and the 158 forward hand-offs, which are ordinary hand-offs and
should not have been dropped.

## The literature on the routes behind the deficit, and one more heuristic tested (2026-12-04)

Read from published work (web search, primary sources where the search surfaced them), for the routes where LC92
calls a change and the curators do not.

| route | what the literature says | bearing on the label |
|---|---|---|
| p14-ARF -> MDM2 -> TP53 | ARF is kept low in normal cells and induced by oncogenic signals (E2F1; MYC and RAS less directly). Basal p53 is similar in ARF-null and wild-type fibroblasts (p21 slightly lower), and p53 responds normally to acute DNA damage without ARF (PMC317045, PMC134697, PMC16227, Nature 443:159). | The curators' "no change" is right for a resting or DNA-damaged cell: the release route carries almost nothing because the displacer is not there. |
| DAXX -> USP7 -> MDM2 -> TP53 | Conflicting. Tang et al. 2006 (ncb1442): lowering Daxx lowers Mdm2. Another study (PMC4353233): DAXX knock-down changed neither p53 stabilisation nor p53 target expression. Daxx also enhances Mdm2's activity towards p53, so the net sign is not obvious. | The experiments' "no change" (6 of 6) is one of the published outcomes. Not decidable from the pathway. |
| XIAP / caspase / DIABLO (the same motif, which the curators DO expect to act) | Smac/DIABLO is mitochondrial and released during apoptosis (PMC3032314, cdd 4401069). XIAP-deficient mice are normal with no detectable apoptosis defect at baseline (Harlin 2001, PMC100282); under TNF + cycloheximide the lack of XIAP raises caspase-3 activation. | Also silent at rest. The curators' expected change belongs to the pathway in its ENGAGED state (an apoptotic stimulus present). |
| SRC / PTPN11 -> RUNX1 | Src-family phosphorylation inhibits RUNX1 in megakaryocyte and CD8 T-cell differentiation and Shp2 reverses it (Huang 2012, Genes Dev 26:1587); in granulopoiesis Src phosphorylation INCREASES RUNX1 trans-activation (PMC4705401). | The sign depends on lineage. "No change" is a defensible pathway-level label; not decidable. |
| MYC:MAX -> CDC25A -> cyclin E:CDK2 -> E2F targets | Myc loss sharply lowers CDK2 activity, CDC25A and cyclin A (PMC1413844, PMC84265); Myc's effects on cyclin E:CDK2 and on E2F-dependent transcription are genetically separable (PMC305784). | The model's direction at CDK2 is supported; carrying it on to every E2F target is the part the literature separates. |

What this adds up to: the labels are written for each pathway in its engaged state, with the actors that belong to
that process present and the conditional ones (p14-ARF in the TP53 pathway) absent. The model has every starting
entity at 1, so a conditional displacer is as present as a constitutive one.

Heuristic tested from this: a gene whose expression Reactome records as positively regulated (779 human genes
have such an event) but only in ANOTHER pathway is "inducible, off here". Result on the curator set: curators say
no change for 56% of such cases against 61% for genes never recorded as induced and 71% for genes induced inside
the scored pathway; LC92 is right on 88.0% against 88.4%. It marks CDKN2A (5 expression events) and nothing else
among the six genes (DAXX, SRC, PTPN11, MAX have none). **Refuted as a general rule**: recorded inducibility does
not predict where curators expect silence.

Verdict by route: p14-ARF, wrong for a known reason that Reactome does not encode in a usable way; DAXX and
SRC / PTPN11, not decidable (published results disagree or depend on lineage); MYC, direction supported, extent
not; the XIAP / DIABLO contrast, explained (engaged state), not usable as a rule.

## A curation record, and p14-ARF marked absent at rest on TP53 (2026-12-04)

Adam: the curators are too busy; use a hand-made list and the literature pipeline, and store why each thing is
added. `curation/annotations.tsv` (with `curation/README.md`) now holds every statement the model would use that
Reactome does not record, each with citations, an origin, a status, and where its effect was measured. Five rows
so far: one `absent_at_rest` (C001, p14-ARF in the TP53 pathway, `proposed`) and four `context_dependent` rows that
record what was read and are used by nothing (DAXX, SRC / PTPN11, MYC, the XIAP / DIABLO contrast).

First trial of an `absent_at_rest` entry, TP53 only, LC92 + `material`, direct solves scored with the plain mean
that reproduces the bench's call on every TP53 case: the p14-ARF starting node is pinned at 0 in every solve
(unless the perturbation is p14-ARF itself, which then sets it), and a readout's fold is taken against the solve
with only that pin. Curator 1,431 -> 1,469 of 1,836; experimental 165 -> 164 of 257; all 36 solves converge.
CDKN2A knockout +49 (it is now the reference state) and DAXX +11; ATM knockout -6, MDM2 and MDM4 over-expression -4
each, MDM4 knockout -3. CDKN2A over-expression still reads a change where curators expect none. So the mechanism
works and one entry is worth about 38 curator cases in its pathway; it is a trial on one pathway with one entry,
not a registered arm.

## Amendment 27 result (2026-12-04): the bench option reproduces the TP53 trial exactly

LC92 with `DS_POOL_SUPPLY_REACH=material` and `--bench DS_ABSENT_AT_REST=curation/annotations.tsv` (one row:
p14-ARF in TP53), at `945a9578` (`lc92_abs_x`, `lc92_abs_expx`), against the amendment 24 arms. Curator 20,849 ->
20,887; experimental 624 -> 623. TP53: curator 1,431 -> 1,469 of 1,836 and experimental 165 -> 164 of 257, the
trial's numbers exactly. Calls change in TP53 only (92 curator, 18 experimental). One starting node held at 0 in one
pathway; its rest solve converges. All three expectations met. As registered, this checks the option, not the
idea.

The request for more rows went to the literature side the same day (their mailbox message 026: per starting protein
of the TP53 pathway, constitutive / inducible with its condition / unclear, with citations; 282 genes). They have
accepted and will return calls with a measured precision; the worked example (p14-ARF inducible by oncogenic
signalling) is their own acceptance check.

## The literature side's first calls, hand-checked and trialled (2026-12-05)

Their reply (mailbox 026 calls file, 027 note): 282 genes of the TP53 pathway called constitutive 186, inducible 7,
unclear 89; precision measured by two reviewers on 34 unseen genes 88% (constitutive 17 of 20, inducible 3 of 4,
unclear 10 of 10); our worked example p14-ARF came out inducible. Their inducible is deliberately strict (a cited
sentence for the low resting level and one for induction), so real inducible proteins are among the unclear.

Hand check of the seven inducible calls (abstracts of every cited PMID fetched from NCBI; the cited sentences are
mostly in full text, so an abstract often shows the induction and not the resting level):

| gene | their condition | hand check | table |
|---|---|---|---|
| CDKN2A (p14-ARF) | hyperproliferative signals | agrees with the hand reading (C001) | proposed |
| FOS | growth factors, serum, UV | textbook immediate-early gene; abstracts show induction, primary sources added for the low resting level | C006 proposed |
| SGK1 | glucocorticoids, serum, growth factors | immediate-early, transcriptionally induced; one cited abstract shows induction, the other two are tumour expression | C007 proposed |
| E2F8 | cell-cycle entry | cell-cycle regulated, present in cycling cells | C008 no action |
| AURKA | tumour-derived vesicles | context-specific, no resting statement | C009 rejected |
| TP53, TP73 | stress | true, but they are what the pathway regulates | C010 no action |

So 3 of 7 inducible calls are usable as absent-at-rest entries, 2 are true and not usable, 1 is a cell-cycle call
and 1 is wrong: about what their own precision figure says.

Trial on TP53 (LC92 + `material`, direct solves, the scoring that equals the bench's call on every TP53 case):

| held absent at rest | curator (1,836) | experimental (257) |
|---|---|---|
| nothing | 1,431 | 165 |
| p14-ARF | 1,469 | 164 |
| FOS | 1,431 (no call moves) | 165 |
| SGK1 | 1,443 (one solve not converged) | 165 |
| all three | 1,475 | 164 |

The pilot pathway had one entry found by hand; the pipeline found the same one and two more, worth 6 further
curator cases. The method works end to end; on this pathway the yield is small because few of its 282 starting
proteins are conditional and the one that mattered was already known.

## Amendment 28 result (2026-12-22): not measured; the bench option cannot hold FOS or SGK1

Three runs on the control build `20261128-2057_0000599_g92_186b` at `d8f5c313`, none scored:

- `g92_abs3`: failed at start, Neo4j was stopped (my error).
- `g92_abs3b` (the registered arm, three rows): refused by the option's guard, "FOS is listed absent at rest but
  has no starting copy this benchmark can pin".
- `g92_abs2` (post hoc, the table without the FOS row, kept outside the repo): refused the same way for SGK1.

Cause: `DS_ABSENT_AT_REST` resolves a listed gene through the benchmark's own pin table (`gene_to_uuids`), which
holds only genes the benchmark perturbs in that pathway. FOS and SGK1 are not perturbed in the TP53 cases. It is
not the wiring: p-FOS (R-HSA-450283), SGK1 (R-HSA-2682356) and p14-ARF (R-HSA-1629813) are each one node with no
in-edge in both the control build and LC92. The three-row TP53 figure recorded earlier (curator 1,431 -> 1,475,
experimental 165 -> 164 on LC92) came from direct solves, not from this option.

So the option as built can apply only rows whose gene the benchmark also perturbs, and amendment 28's question is
still open. To answer it the option must resolve a listed gene to its starting nodes from `nodes.csv` (by the
row's stable id), with a test, before the arm is re-run under a new amendment.
