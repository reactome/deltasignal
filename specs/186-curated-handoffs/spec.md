# specs/186: curated hand-offs the generator drops

**Status:** registered 2026-11-28, before any build or benchmark run.
**Requested by:** Adam, 2026-11-28: find the cause in the generator code before calling it a bug; connect a set to its
members in the following reaction, to preceding and following events alike; then "build everything", run every axis,
and reconsider the other rules, because this is "almost for sure right".

## What the design is, and what is not a bug

An entity between two reactions gets its own node per position, and two reactions share a node only where Reactome
links them by `precedingEvent` and they hold the same entity (Phase 2 of `create_pathway_logic_network`). One Reactome
reaction becomes one copy per choice of set members. Both are intended.

specs/185 called "unconnected copies" one defect. Read against the code and Release 98, its three examples are three
different things:

| Example | Verdict |
|---|---|
| RAS:GTP: 93 of 148 copies unused | **By design.** 56 of the 62 reactions that make RAS:GTP have no curated following reaction that uses it (51 have none at all). The gap is Reactome's event links. |
| Active mTORC1 made by AKT (R-HSA-377186) feeds nothing | **Generator.** A regulator reads one curated producer only. |
| p-T,Y MAPKs released by R-HSA-5672980 feeds nothing | **Generator.** A capped reaction's set output is not handed to a curated follower. |

## The two changes (logic-network-generator, branch `curated-handoffs-186`, both off by default)

1. **`LNG_REGULATOR_ALL_PRECEDING`.** `append_regulators._existing` returns the first produced copy whose producer is a
   curated preceding reaction. "mTORC1 phosphorylation of S6K" (R-HSA-165718) has `precedingEvent` to both R-HSA-165680
   and R-HSA-377186; only the first is read. For an *input*, Phase 2 already joins every preceding producer. Under the
   flag, a regulator or catalyst with two or more such copies reads one pool of them (`variant_pool`, OR). No copies are
   merged, so no cycle can be welded (the specs/053 failure).
2. **`LNG_CAPPED_SPLIT_PRODUCED`.** A reaction with more than `LNG_MAX_VARIANTS` (512) copies that passes every
   fallback is one copy writing each output under its plain id; `_wire_capped_outputs` joins that node to the member
   nodes a curated follower reads, but skips a member node another reaction also makes. Under the flag it is fed too.
   Targets stay limited to curated followers.

## Structural measure (registered first)

`bench/analysis/186/handoff_186.py BUILD OUT`: for every `precedingEvent` pair inside one pathway and every entity the
preceding reaction outputs and the following one uses under the same stable id (input, catalyst or regulator), is a
node the first makes joined to a copy of the second, directly or through identity edges only (`variant_split`,
`variant_pool`, `set_member`, `specialization`)? Reported per role and per cap state, before and after.

- **S1:** the count of unconnected curated hand-offs falls, and no hand-off connected before is unconnected after.
- Hand-offs still unconnected are listed by cause. A cause that is a third code path (for example a capped reaction
  whose follower reads a pool) is fixed under this spec as an amendment written before its build.

## Builds (Release 98, generator branch commit, `scripts/catalog.sh build --variant`)

| Build | Pathway list | Flags |
|---|---|---|
| C92 | the 92 benchmark pathways | both off (control) |
| A92 | the 92 benchmark pathways | both on |
| A28 | the 28 top-level pathways | both on (baseline: `20261126-2322_d6d026b_top98`) |

- **Control:** C92 must reproduce the served Release 98 record: no predicted class differs on the curator and
  experimental axes. A difference stops the analysis until traced.
- Single-flag builds of the 92 list are added if A92 moves any class, to attribute the movement.

## Axes

- 92 list: curator (tuning, held-out) and experimental (`catalog.sh bench --build`), korkut.
- 28 list: Lun 2019 (`bench/analysis/180/lun_report.py`), HPN-DREAM stimuli (specs/184–185 scoring), korkut, decryptM.
- Every axis is FIT or SELECT; nothing here is a held-out test.

Reported per axis: fixed and broken with the exact McNemar p, pathways moved of how many, RAF set aside beside the
headline, converged solves, and every moved case group traced to the edges that changed.

## Reading the result

This is a faithfulness change: the curator's link is in the database and the network did not carry it. Adoption is
Adam's. Registered guards, read on A92 against C92:

- **G1 (no-harm):** curator held-out net ≥ −20 and experimental net ≥ −5, RAF set aside. A failure is traced case by
  case before anything else is said; a loss that was right only through the missing link is recorded under specs/108.
- **G2:** converged solves do not fall by more than 1% on either axis.

Written before the run:
- p70S6K (HPN stimuli) is called UP under insulin and EGF; p90RSK and free p-ERK become reachable from EGF.
- Curator held-out moves by tens of cases, not hundreds; I do not predict the sign.
- The model − reachability gap on Lun stays inside its interval.

## Stage 2 (after stage 1 is reported): the other rules

Rules that compensate for a missing connection are re-measured on the new build, one at a time, off against on:
the regulator fallback "else any produced copy", `DS_RECYCLED_TWIN`, `DS_RNA_TWIN`, `DS_CARRIER_LOOP_MODE=closed_twin`
and `DS_CARRIER_COMPONENT_TWIN`, `LNG_SPECIALIZATION_BRIDGE`, and the variant cap itself (uncapped sizes are counted in
research.md). The list and its gates are registered as an amendment before those runs.

## Amendment 1 (2026-11-28, written before its builds): a capped follower that reads a pool

The audit of the first arm build (`20261128-1540_809b645_a28_186b`, generator `809b645`) is S1: 54 unconnected curated
hand-offs fall to 8, none connected before is lost. The 8 are six reaction pairs with one cause, the third code path
this spec allowed for: the preceding reaction is capped and writes the entity under its plain id; the following
reaction is capped too and reads `<stId>::pool`; the pool is fed by variant nodes whose only out-edge is
`variant_pool`, which `_wire_capped_outputs` does not count as use by the follower, so the plain output feeds nothing
(R-HSA-983140 → R-HSA-983156, E3:Ub:substrate).

Change, under the same flag `LNG_CAPPED_SPLIT_PRODUCED` (generator `c186` commit after `809b645`): a variant node read
through a pool counts as consumed by the reactions that read that pool. The plain output then feeds those variant
nodes by `variant_split`, as it does for a follower that reads them directly.

Builds A92b and A28c repeat A92 and A28 at that commit. A92's results (no case moves on curator, experimental or
korkut) are kept as the record of the first two changes; A92b is read against the same control. The first arm's Lun
and HPN runs on `a28_186b` are reported beside A28c's.

## Amendment 2 (2026-11-28, written before its build): a gene makes its own product

Stage 1b (research.md) traced 125 curator held-out errors to one cause: a reaction whose one input is a set of genes
is enumerated as every gene making every product, because output sets are bound to input sets by reference entity and
a gene and its protein have different ones. Adam, 2026-11-28: "ok" to the proposed fix.

**Change** (generator `LNG_GENE_PRODUCT_BINDING`, off by default): where a reaction has exactly one input that is a
set of two or more genes, each gene gets its own copies, which read that gene and write only the outputs it encodes
(its sequence entity, a set holding it, or a complex with it as a component or set member), paired by gene name. An
output no gene of the set encodes is written by every copy, as before. The gene set is never pooled past the cap.

**Build:** G92, the 92 benchmark pathways on Release 98 with this flag only (the three hand-off flags off), against
the same control `c92`.

**Gate** (a false-alarm fix, so the 2026-11-16 form):
- **P1:** on the curator held-out cases whose call moves, fixed > broken by an exact sign test at p < 0.05.
- **P2 (sensitivity guard):** held-out recall of measured changes falls by no more than 0.005.
- Reported, not gated: tuning, experimental, korkut, converged solves, pathways moved of how many, every broken case
  traced.

Written before the build: Interferon gamma gains about 75 and Interferon α/β about 50, almost all over-expression
false alarms; a handful of other pathways move by a few cases; I expect fewer than 10 broken.

The alternatives question (a knocked-out member of a set of alternatives reads as a proportional fall where curators
expect no change: RUNX1 H3F3A, ROBO RPL10 and RPL22) is not changed here.

**Amendment 2, second build (written before it).** G92 (`20261128-2005_8100a85_g92_186`) passes P1 as built: 49
held-out cases fixed, 0 broken (Interferon α/β 42, NOTCH1 4, Interferon gamma 3). Interferon gamma's false alarms
stay, traced to the readout, not the network: a set readout that has no node of its own is read through
`entity_reaction_proxy_mapping.csv`, which lists every copy of the producing reaction, including the copies of other
genes that no longer write that set. Under the same flag the mapping now lists a producing copy only for the species
it writes (generator `8100a85` + 1). G92b repeats G92 at that commit, same control, same gate.

## Amendment 3 (2026-11-29, written before its builds): regulators connect only where curated or drawn

Found while tracing the Signal Transduction loop (research.md, "The loop and the diagrams"). Two generator
behaviours break the design rule (an entity has its own node per position unless a curated link joins two positions):

1. **The fallback.** A catalyst or regulator with no curated preceding producer is attached to ANY copy some reaction
   makes (`append_regulators._existing`, "else any produced copy"). 605 of the 616 regulator edges inside the
   3,927-node loop are that fallback.
2. **Diagram regulator links are not read.** `_drawn_pairs` pairs a producer's output glyph with a consumer's input
   and catalyst glyphs only. The diagrams also draw activator and inhibitor glyphs (591 entries in the 108 local
   Release 98 diagrams). An audit on 2026-07-16 found reading them inert; that was because of the fallback, which
   already joined every regulator to a produced copy by identity.

**Changes** (generator branch `curated-handoffs-186`, both off by default):
- `LNG_DIAGRAM_REGULATORS`: a producer's output glyph that a consumer draws as activator or inhibitor is a drawn
  link. It only chooses the copy the regulator reads; it is not added to the connection table, so it merges no
  input.
- `LNG_REGULATOR_LINKED_ONLY`: a catalyst or regulator reads a produced copy only through a `precedingEvent` or a
  drawn link (input, catalyst, activator or inhibitor glyph). Otherwise it reads a starting copy of its own, one per
  entity per pathway. A regulator entity nothing in the pathway makes is unchanged.
  Clarified before the builds (generator `ebec51c`): an unlinked catalyst or regulator that is also an input of
  the same reaction copy (a complex modifying itself) is that input, not a new copy.

**Diagrams for top-level builds.** The Release 98 diagram files for every human pathway are fetched from Reactome's
public download site (Adam approved, 2026-11-29; the current release is 98 and a sampled file is byte-identical to
the local mirror), and top-level builds run with `LNG_DIAGRAM_SUBPATHWAYS` (specs/070) so a top-level pathway reads
its sub-pathways' diagrams.

**Builds** (Release 98; every arm carries `LNG_GENE_PRODUCT_BINDING`, adopted in principle by Adam 2026-11-29):
- control: `20261128-2057_0000599_g92_186b` (pairing only).
- **D92**: + `LNG_DIAGRAM_REGULATORS` + `LNG_REGULATOR_ALL_PRECEDING` (several linked producers are one pool;
  alone it moved no case on the 92).
- **F92**: D92 + `LNG_REGULATOR_LINKED_ONLY`.
- **T28**: the 28 top-level pathways with F92's flags, `LNG_CAPPED_SPLIT_PRODUCED` and `LNG_DIAGRAM_SUBPATHWAYS`,
  read against `20261128-1642_077141d_a28_186c` and `20261126-2322_d6d026b_top98`.

**Measures**
- Structural, per build: cyclic nodes and the largest cyclic component; the regulator and catalyst edges by support
  (curated link, drawn link, own starting copy); the hand-off audit; on T28 whether Signal Transduction solves.
- Also counted on the 92: drawn pairs that are a `precedingEvent` and the reverse (a `precedingEvent` no diagram
  draws).
- Cases, D92 and F92 against the control: curator tuning and held-out, experimental, korkut; fixed and broken with
  an exact sign test, with RAF and with RAF set aside; pathways moved of how many; converged solves; the largest
  groups of broken cases traced. T28: Lun (protocol of record) and the HPN stimuli if Signal Transduction solves.

**Reading.** This is a faithfulness change, so no accuracy gate decides it; adoption is Adam's. Reported as it
falls. Written before the builds: D92 alone moves fewer than 50 cases on any axis. F92 moves many, and I expect a
net loss on curator held-out of some hundreds, because most regulator connections in the loop had no curated link
and the diagrams draw far fewer than the fallback made; a knocked-out regulator that is its own starting copy is
still pinned by the bench, so losses should be cases where the perturbed gene sits upstream of the regulator.

**Benchmark side (counted, nothing changed):** how many benchmark perturbations pin, and how many readouts read, a
DNA-level entity (a gene or its transcript) rather than the protein, per axis.

**Amendment 3, build correction and a fourth arm (2026-11-29, before any arm was scored).**
- The first D92 and F92 builds (`20261129-0801_ebec51c_d92_186`, `..._f92_186`) are INVALID: I left out
  `LNG_DIAGRAM_DIR`, so they read the Release 97 diagrams (89 of 216 files differ from 98). Their arms were stopped
  before any result; nothing from them is used. D92 and F92 are rebuilt with `~/reactome-diagrams/98`, as the
  control was.
- Counted meanwhile (`diagram_agreement_186.py`): 9 of the 92 benchmark pathways have a covering diagram that draws
  no reaction (it draws sub-pathway boxes): TP53 transcription, DNA Repair, DSB Repair, WNT, RHO GTPases and four
  more. They get no diagram connection today. So a fourth arm, **S92**: F92 plus `LNG_DIAGRAM_SUBPATHWAYS`, reading
  the full Release 98 mirror (`~/reactome-diagrams/98-all`, 1,390 pathways; the 216 files of the old mirror are
  byte-identical in it). Same control, same measures. No prediction beyond: it moves cases mostly in those nine.

## Amendment 4 (2026-11-29): is every loop in a generated network in Reactome?

Adam (2026-11-29), after the top-level build: "I think you need to trace the loops and make sure the generator is
acting correctly still. I feel like there must be a reason we are creating loops. You will need to make sure each
loop in the LNs is in Neo4j." Amendment 3 called the Signal Transduction loop "curated and drawn connectivity" from
counts alone. This amendment checks it link by link. It is an audit: no build, no solve, no case is scored.

`bench/analysis/186/loop_provenance_186.py BUILD_DIR OUT_PREFIX` (its header is the full definition):

- **Edges.** Every `input`, `catalyst`, `regulator` and `output` edge inside a cycle is looked up in Neo4j: that
  reaction must hold that entity (or a set containing it) in that role, with the regulator's sign.
- **Joins.** Where a cycle enters an entity node as reaction A's output and leaves as reaction B's participant, the
  pair must be linked: `pe` (B `precedingEvent` A), `flow` or `reg` (the diagram draws A's output glyph as B's input
  or catalyst, or as its activator or inhibitor), or `self`. Otherwise the join is `none`: the generator's own. Set
  pass-throughs (`variant_pool`, `variant_split`, `set_member`) are followed to the reactions at their far end
  (`pass_linked` / `pass_none`). Any other structural edge is `struct`.
- **Loops recomputed** with joins removed: `all` (as generated), `linked` (without `none` and `pass_none`),
  `curated` (also without `struct`), `pe_flow`, `pe_reg`, `pe`.

Builds: the control `20261128-2057_0000599_g92_186b`, S92 `20261129-0843_ebec51c_s92_186`, and the top-level
T28 `20261129-0928_ebec51c_t28_186`.

Written after a first look at one pathway (TP53 on S92), which is what showed that joins without a link exist.
Expectation recorded then: every edge is curated; a minority of joins are unlinked, through merges that are
transitive (one node serving several producer and consumer pairs).

What would count as the generator acting incorrectly: cyclic nodes that are in a loop under `all` and not under
`linked`, other than through structure a spec adopted on purpose (the specs/102 summation supplement, the
ubiquitin depletion pass, specialization bridges, recycle edges).

## Amendment 5 (2026-11-29, written before its builds): an input reads exactly its linked producers

Amendment 4 found that a Phase 2 merge is transitive. Adam's rule (2026-11-29): if reactions 1 and 2 precede
reaction 3 through entity 1, entity 1 is one node there. The side effect is that when reaction 2 also precedes
reaction 4, reaction 1's product reaches reaction 4 with no link. Adam: "yes please fix this."

Generator `LNG_EXACT_HANDOFFS` (off by default, commit `7f82ffd` on `curated-handoffs-186`): a linked input reads
its one producer's own copy, or, with several producers, one shared node per distinct set of producers, which each
of those producers writes as well. A producer's own copy that nothing then reads is dropped. Catalysts, regulators
and pools are not changed by this flag (the capped-pool rule of amendment 4 is a separate change, not made here).

Builds (Release 98, `--env LNG_DIAGRAM_DIR=~/reactome-diagrams/98-all` on both):
- **X92**: the S92 environment plus `LNG_EXACT_HANDOFFS=1`, 92 pathways. Control: S92.
- **XT28**: the T28 environment plus the flag, 28 top-level pathways. Control: T28.

Measures, in order:
1. `loop_provenance_186.py` on both: `none` joins of role `input`, cyclic nodes, largest loop.
2. `structure_186.py`: nodes and edges (the change adds nodes).
3. X92 on curator, experimental and korkut against S92 with `compare_186.py`, every moved pathway traced to a case.

Expectations, recorded now: `none` joins with role `input` fall to zero in both builds; S92's cyclic nodes fall by
fewer than 1,000; the Signal Transduction loop stays above 8,000 nodes (its pool joins remain); fewer than 50
curator cases change class. No gate: this is a faithfulness change, and adoption is Adam's.

## Amendment 6 (2026-11-30, written before its arms): the MDM2 pool's supply under the new wiring

On Y92 every MDM2, MDM4 and AKT perturbation in TP53 reads exactly 1.00 (research, amendment 5). The MDM2 pool's
only outside producer is its expression reaction, which TP53 regulates, and TP53 is downstream of the pool. The
default pool supply test (specs/039 review finding 6) does not count a producer the pool itself reaches, so the
pool has no supply and rests at baseline. specs/071 wrote `DS_POOL_SUPPLY_REACH=material` for this case (the
reach test follows material edges only, so a regulated expression stays a supply) and left it off until a
faithful build was canonical.

Arm: Y92 with `--server DS_POOL_SUPPLY_REACH=material`, scored against Y92 as scored in amendment 5, on curator,
experimental and korkut. Expectation: in TP53 the MDM2 knockout reads UP and MDM2 over-expression DOWN again;
AKT and MDM4 perturbations leave 1.00; little moves outside TP53. If MDM2 still reads 1.00 the suspicion is wrong.
No gate; adoption is Adam's.

## Amendment 7 (2026-11-30): loop length

Adam (2026-11-30): "I feel like the fact that there are loops that large indicates something very wrong. I would
expect there to be loops in general maxing out at say 20 nodes long. I recommend fixing the fix till it is complete
enough that we can turn it on." `bench/analysis/186/loop_lengths_186.py` measures the shortest loop through every
cyclic node (the component size reported until now is not a length) and, with `DROP_EDGE_TYPES`, the same with an
edge type left out. Analysis only; results in research.md. The working target from here on: no node whose shortest
loop is over 20 nodes unless every join on that loop is curated or drawn.

## Amendment 8 (2026-11-30, written before its builds): a pool reads only linked copies

Amendment 4's second mechanism and amendment 7's main cause of long loops in Signal Transduction. Generator
`LNG_POOL_LINKED_ONLY` (off by default): in `_wire_variant_pool_refs` a variant key contributes to a pool only the
copies made by a reaction that precedes, or is drawn into, a reaction reading the pool (the same table the
regulator rule uses); a key with no such copy contributes one starting copy of its own.

Builds (Release 98, `LNG_DIAGRAM_DIR=~/reactome-diagrams/98-all`), the flag alone on the earlier environments so
its effect is separable from exact hand-offs:
- **P92**: the S92 environment plus `LNG_POOL_LINKED_ONLY=1`. Control: S92.
- **PT28**: the T28 environment plus the flag. Control: T28.

Measures: `loop_lengths_186.py` and `loop_provenance_186.py` on both; pool and carrier-loop table row counts
against the control before any scoring (amendment 5's lesson); P92 on curator, experimental and korkut against S92.

Expectations: in Signal Transduction the nodes whose shortest loop is over 20 fall from 5,394 (T28) to under
2,500, and its largest component to under 6,000; unlinked joins through pools on the 92 pathways fall from 487 to
under 100 (the specs/102 supplement pools are built elsewhere and stay); fewer than 100 curator calls change.

## Amendment 9 (2026-11-30, written before its build): the specs/102 summation regulations, checked

Adam (2026-11-30), on the three regulations specs/102 added from reaction summations: "we maybe should not be
doing this. Or if we are doing it we need to make sure we are doing it correctly."

Checked against Neo4j (Release 98) before anything was built:
- In all three the regulator is the product of one named reaction and has no curated use at all (no input,
  catalyst or regulator role), and the summation text does state the effect. The join from the source reaction to
  each target is therefore the rule's own; it is not a `precedingEvent` and is not drawn.
- **Defect, fixed (generator `8a4cb5a`):** E3's target test, "catalysed by CDK4/6", reached R-HSA-912458
  (Formation of meiotic heteroduplex) in the top-level Cell Cycle build; its catalyst merely contains CDK4. E3 now
  requires a cyclin D in the catalyst. No benchmark pathway holds that reaction.
- **Noted, not changed:** E2's regulator (p-T-CDKN1A/B) is also made by a disease reaction (AKT1 E17K,
  R-HSA-2399969); non-disease builds do not hold it.
- Open modelling question, not settled here: E1 adds an inhibitor where RB1 binding already consumes the E2F
  complex, and E2 writes a sequestration as an inhibition of the binding reaction.

Arm: **N92**, the S92 environment with `LNG_SUMMATION_REGULATIONS=0`, against S92 on curator, experimental and
korkut, with loop lengths. Expectation, from specs/102: about 170 tuning curator cases and about 6 experimental
cases lost, all in Mitotic G1 and S phase, and Mitotic G1's largest component falling from 862 to about 139.
Whether the supplement stays is Adam's decision; this measures what it is worth on the current wiring.

## Amendment 12 (2026-11-30, written before its builds): identity joins stay inside one lowest-level pathway

From research amendment 11: every generator-made edge on a long loop is a join by identity with no curated link,
and the long loops of a top-level build run through such joins between its sub-pathways. Adam's rule of 2026-11-03
(pathways join only through curated connections, never shared molecules) applied inside a build.

Generator, both off by default (commit on `curated-handoffs-186`, see research for the sha):
- `LNG_IDENTITY_SCOPE=leaf`: when a root complex is assembled from components, a copy that some reaction
  PRODUCES is joined only if it and the complex share a lowest-level pathway (the pathway that directly holds a
  reaction; a node takes the pathways of the reaction copies it touches). Starting copies are not restricted.
- `LNG_UB_DEPLETION_UPSTREAM=1`: the ubiquitin pass depletes a copy of the substrate only if that copy feeds the
  ubiquitination (a directed path to the reaction copy, depletion edges not counting), not every copy in the pathway.

Not changed by this amendment: pools (amendment 8), the transitive merge (amendment 5), specialization bridges,
recycle edges, capped splits.

Builds (Release 98, `LNG_DIAGRAM_DIR=~/reactome-diagrams/98-all`; amendment 8's corrected pool rule on, exact
hand-offs off):
- **Q92**: the S92 environment plus `LNG_POOL_LINKED_ONLY=1`, `LNG_IDENTITY_SCOPE=leaf`, `LNG_UB_DEPLETION_UPSTREAM=1`.
  Controls: S92, and P92c (the pool rule alone) to separate the two new rules from it.
- **QT28**: the T28 environment plus the same three. Control: T28.

Measures, in this order: pool and carrier-loop table row counts against S92 (before any scoring);
`loop_lengths_186.py` and `loop_causes_186.py`; Q92 on curator, experimental and korkut, every moved pathway traced.

Expectations: on QT28 no node has a shortest loop over 50, and nodes over 20 fall from 7,573 to under 1,200 (the
348 curated ones, DNA Repair's unlinked merges, and what specialization bridges and capped splits still carry).
On Q92 curator held-out falls: specs/030's assembly joins were worth +197 there, mostly IFN α/β, and some of that
is cross-pathway; I expect a loss of 20 to 150 held-out cases and will trace it rather than gate on it. This is a
faithfulness change; adoption is Adam's.

## Amendment 14 (2026-11-30, written before its builds): the expression rule agreed with the curator

Adam looked at the traced example on the diagram (CCNA2, R-HSA-68905, made by R-HSA-8964588; "p130 (RBL2) binds
Cyclin E/A:CDK2", R-HSA-1363306): CCNA2 is not an input of the second reaction at all; it sits three levels inside
the input complex R-HSA-187496, in a set of four alternatives. He then discussed it with Reactome curator Karen:
"we agree that in the case where a gene is being expressed in one part of the pipeline that it can be linked to
other places where it is either a root input or a component of a root input. if this is not loose enough to solve
all our problems then we should revisit."

Generator `LNG_IDENTITY_SCOPE=expression` (commit on `curated-handoffs-186`, see research):
- A gene-expression reaction is defined in the database: its output is a protein, no input is that protein, and an
  input holds the gene or the mRNA of the same gene name (`EXPRESSION_PRODUCTS_QUERY`; it returns exactly the 20
  expression reactions of Mitotic G1).
- A copy made by such a reaction may be joined, anywhere in the pathway, as a component of a starting complex, and
  a starting copy of the same protein reads it.
- No other produced copy is joined into a starting complex by membership (stricter than `leaf`, which allowed any
  produced copy inside one lowest-level pathway). A copy the starting node can already reach is still refused.

Builds (Release 98, `LNG_DIAGRAM_DIR=~/reactome-diagrams/98-all`; pool rule and `LNG_UB_DEPLETION_UPSTREAM` on,
exact hand-offs off): **E92** (S92 environment plus the three) against S92 and Q92; **ET28** (T28 environment plus
the three) against T28 and QT28.

Measures, in order: pool and carrier-loop tables; `fidelity_186.py`; `loop_lengths_186.py` and `loop_causes_186.py`;
E92 on curator, experimental and korkut; moved pathways traced.

Expectations: Mitotic G1's curator loss under `leaf` (54 / 179) is NOT recovered, because the cases that broke
(PPP2R1A, RBL1, RBL2 and the tyrosine kinases) run through dephosphorylated p130/p107 re-entering their complexes,
which is not gene expression; if so that is the "not loose enough" case to bring back to Adam and Karen. On ET28,
loops over 50 stay out of Cell Cycle and Immune System; Signal Transduction is about as QT28. Curator held-out
within ±60 of Q92.

## Amendment 16 (2026-11-30, written before its builds): joins between islands of curated reactions

Adam (2026-11-30): a join that connects parts of the graph that would otherwise be disjoint is good; a terminal
output linked back to a root input at will makes loops everywhere. Research amendment 15: with an island defined
as a group of reactions connected by `precedingEvent` or drawn links, between-island joins never closed a loop in
Cell Cycle, Signal Transduction or Mitotic G1, and no cycle of islands existed.

Generator `LNG_IDENTITY_SCOPE=expression_islands`: as `expression`, and a produced copy not made by gene expression
is also joined into a starting complex when the reactions that make it and the reactions that read the complex
share no island and the join adds no cycle of islands (checked as joins are made, in the boundary pass's
deterministic order). Everything else stays refused.

Builds (as amendment 14 otherwise): **I92** against E92 and S92; **IT28** against ET28 and T28. Same measures and
order. Expectations: loop lengths on IT28 equal to ET28's within 50 nodes over 20 (between-island joins close no
loop); on I92 fewer than 60 curator calls change against E92, since Mitotic G1 has one between-island join and
most benchmark pathways are nearly one island; the value of this rule, if any, is in top-level builds, where it
restores 200 to 460 joins per pathway that connect otherwise unconnected reactions.

## Amendment 17 (2026-11-30, written before its builds): an identity join may not close a loop

Adam (2026-11-30): "it is really if the edge creates a loop or not. it should only ever go towards a root input and
only when it does not create a loop. unless you can think of a better rule." And: "mine is on top of honouring
preceding event stuff and edges annotated in diagrams."

This is what the boundary pass already intends (it refuses a copy the starting complex can reach, specs/018), but
it tests the network as it stands when the complex is assembled; specialization bridges, recycle edges and capped
splits are added later and close loops through joins that had passed. Amendments 12, 14 and 16 were stand-ins
(same lowest-level pathway; gene expression; between islands). Adam's rule replaces them as the base.

Generator `LNG_IDENTITY_JOINS` (`src/loop_free_joins.py`, written on branch `loop-free-186` so the running builds
are not disturbed; default `as_built`):
- `loop_free`: on the FINISHED network, every identity join (a boundary `assembly` or `set_member` edge whose
  source a reaction produces) that lies on a cycle is re-pointed to a starting copy of that entity; repeated until
  none is on a cycle. Nothing else is ever cut: `precedingEvent` merges, drawn links and reaction edges stay, and a
  curated loop stays a loop.
- `loop_free_expression`: the same, but a join whose source is the product of a gene-expression reaction is kept
  even on a cycle (the amendment 14 exception, for PTCH1-type feedback).

`LNG_IDENTITY_SCOPE` is off in both, so every join the generator used to make is made and only loop-closing ones go.

Builds (Release 98, 98-all diagrams; pool rule and `LNG_UB_DEPLETION_UPSTREAM` on as in E92): **L92** and **LT28**
(`loop_free`), **LE92** and **LET28** (`loop_free_expression`), against S92/T28 and E92/ET28. Measures in the usual
order: tables; `fidelity_186.py`; loop lengths and causes; curator, experimental, korkut; plus one new check, that
NO identity join lies on a cycle in the written network.

Expectations: under `loop_free` no loop needs an assembly edge from a produced copy (0 by construction; the check
must confirm it); Cell Cycle on LT28 has at most 20 nodes over 20; curator on L92 lands between Q92 (20,475) and
S92 (20,573), with Mitotic G1 the pathway to watch (its expression joins close loops, so `loop_free` may lose the
cases `leaf` lost and `loop_free_expression` keep them); Hedgehog under `loop_free` returns to S92's answers.

## Amendment 18 (2026-12-01, written before its arms): the pool supply rule on the loop-free wiring

Amendment 6 tested `DS_POOL_SUPPLY_REACH=material` only on Y92 (exact hand-offs), where the MDM2 gene knockout
already propagated; it was never tested on the wiring that keeps the merge. Traced now on LE92 (one solve, TP53):
under the default rule the knockout zeroes "TP53 stimulates MDM2 transcription" but MDM2 (R-HSA-69486) stays at
1.00, because its only outside producer is that TP53-regulated reaction and the default supply test drops a
producer the pool can reach. Under `material`: knockout → MDM2 0, TP53 tetramer 3.14×, CDKN1A mRNA 9.85× (the
expected direction). Over-expression (80×) → MDM2 100× but TP53 tetramer 1.87× UP, the wrong direction; not traced.

Arm: LE92 with `--server DS_POOL_SUPPLY_REACH=material`, against LE92 as scored in amendment 17, on curator,
experimental and korkut. Expectations: TP53 gains on curator for MDM2, MDM4 and AKT knockouts (expected UP) and
loses or stays wrong for their over-expression; net positive in TP53 by more than 100 curator cases; fewer than 30
curator calls change outside TP53 (specs/071 found the rule a no-op on the canonical build). No gate; adoption is
the maintainer's.

## Amendment 19 (2026-12-01, written before its arms): folds against the resting state

Amendment 18's result traced to this: on LE92 under `DS_POOL_SUPPLY_REACH=material` the nominal baseline (every
node at 1) is a fixed point of the closed TP53-MDM2 loop but an unstable one. A 1% dose on the MDM2 gene in either
direction puts the TP53 tetramer at 2.16x and CDKN1A mRNA at about 4.7x; the dose series from there is ordered as
biology expects (0.5x gene -> 2.51, 2x -> 1.97, 10x -> 1.93, 80x -> 1.87). Every perturbation that touches the loop
therefore reads "about 2x UP" whichever way it pushes, because the fold is taken against a state the model never
rests in.

Measurement, bench side only (`DS_REFERENCE=baseline` default | `nudge`, in `bench/benchmark_vs_mpbiopath.py` and
`bench/korkut_bench.py`): under `nudge`, each perturbation is solved a second time with the same pinned nodes at
0.99x (knockout or inhibition) or 1.01x (over-expression), no edge cuts, and a readout's fold is its aggregate in
the perturbed solve over its aggregate in that reference solve. The server and its solves are unchanged.

Arms: LE92 with `--server DS_POOL_SUPPLY_REACH=material --bench DS_REFERENCE=nudge` against the amendment 18 arm
(same server, default reference), on curator, experimental and korkut; and LE92 with the default supply rule under
`nudge` against the amendment 17 arm, as the control that the reference changes little where the baseline is stable.

Expectations:
- TP53 with `material`: MDM2/MDM4 over-expression moves from UP to DOWN at the TP53 readouts, and knockouts stay UP;
  TP53 curator gains more than 100 cases over the amendment 18 arm; the korkut loss of amendment 18 (-60) mostly
  returns.
- Control (default supply rule): fewer than 1% of curator calls change.
- Known weakness, to be read in the results and not fixed first: a 1% nudge is itself a perturbation, so a readout
  that is a switch (RAF, specs/054) has its reference on whichever side the nudge tips it; such cases will read
  NORMAL where the default reads a rail. Calls that change in RAF are reported separately.
- If reference solves converge less often than perturbed solves by more than 2 points, the measure is not usable
  as it stands and that is the result.

No gate; this is a measurement of whether the reference is the defect. Any adoption (and whether the product
should serve folds against a resting solve) is the maintainer's.

## Amendment 20 (2026-12-01, written before its arms; post hoc to amendment 19): the reference only where both nudges agree

Amendment 19 failed because a 1% nudge cannot tell a displaced resting state (TP53-MDM2: both directions land in
the same state) from a switch around the baseline (PIP3: the two directions land in opposite states). The rule
below was thought of after reading amendment 19's cases, so anything it gains on these axes is post hoc.

Bench `DS_REFERENCE=resting`: each perturbation gets two reference solves, the same pins at 0.99x and at 1.01x,
no edge cuts. For each readout, if its two reference aggregates agree within 5% of the larger
(`REFERENCE_AGREE`, fixed here, not tuned), the fold is taken against their mean; otherwise against the nominal
baseline as today. Pinned by `bench/test_reference_186.py`. The log now prints how many reference solves converged
and how many readouts used the reference.

Arms, on LE92: `--bench DS_REFERENCE=resting` with `--server DS_POOL_SUPPLY_REACH=material` on curator,
experimental and korkut against the amendment 18 arms, and the curator control under the default supply rule
against the amendment 17 arm.

Expectations:
- TP53 keeps most of amendment 19's gains (curator more than +120 with `material`, experimental more than +15,
  korkut more than +100).
- PIP3 does not move by more than 10 cases on any axis (the switch keeps the baseline).
- Calls changed in the control fall from 1,897 to under 700; the remainder are listed by pathway and three are
  traced before any claim (DSB Repair and pluripotent stem cells lost about 300 each under `nudge` and are not
  yet understood: a symmetric reference there would still cancel them).
- Reference solves converge within 2 points of the perturbed solves; if not, the measure is not usable.

No gate. Adoption, and whether the product should serve folds against a resting solve, is the maintainer's.

## Amendment 21 (2026-12-01, written before its arms): the carrier rule over every copy of the release reaction

Traced on LE92 (TP53, one solve per dose): once the diagram hand-off joins the USP7 released by "USP7
deubiquitinates MDM2" with the USP7 that "DAXX binds Ub-MDM2 and USP7" consumes, the MDM2 ubiquitination cycle is a
pool with USP7 as its carrier and USP7 has no producer outside the pool. `pool_carriers.csv` lists ONE copy of the
release reaction; the reaction has two variant copies, so under the default `DS_CYCLE_CARRIER_RELEASE=listed` the
carrier reads the other copy's flux: USP7 is 0x at a 1% DAXX knockdown and 100x at 1% up. This is the specs/072 case
(`reaction`: every copy of a listed release reaction is a release step), which was a no-op on the canonical build and
left off. Under `reaction`, with `DS_POOL_SUPPLY_REACH=material`: USP7 rests at 1.00; the MDM2 gene at 0.99x / 1.01x
leaves the TP53 tetramer and TIGAR within 0.3% of 1 (the unstable baseline of amendments 18-20 is gone); MDM2
knockout reads TIGAR 2.00x and 80x reads 0.24x; DAXX knockout lowers MDM2 to 0.44x.

Arms, LE92, default reference: `--server DS_POOL_SUPPLY_REACH=material --server DS_CYCLE_CARRIER_RELEASE=reaction`
on curator, experimental and korkut, against LE92 as built (amendment 17) and against the amendment 18 and 20 arms;
and `DS_CYCLE_CARRIER_RELEASE=reaction` alone on curator, to separate the two settings.

Expectations: TP53 gains more than 200 curator cases over LE92 as built and more than the amendment 20 arm
(+151 in total there); the DAXX class (about 100 cases expected no change) stays wrong, now through MDM2 and not
through USP7; fewer than 50 curator calls change outside TP53; experimental and korkut do not fall below LE92 as
built (592, 8,454). Two MDM2 solves at 1% did not converge in the trace; convergence is reported.
No gate; adoption is the maintainer's.

## Amendment 22 (2026-12-01, written before its arms): the release-copy rule in the generator

Amendment 21's setting belongs in the pool table. Generator `LNG_POOL_RELEASE_COPIES` (default off, branch
`loop-free-186` at `e6910a6`, pinned by two tests in `tests/test_pools.py`): a pool carrier's release steps include
every variant copy of the release reaction that writes the carrier, on the pool's paths or not. Build LR92
(`20261201-2221_e6910a6_lr92_186`) is LE92's settings plus the flag. Against LE92 the carrier table grows in two
pathways only: TP53 (26 -> 28 rows) and RAF/MAP kinase cascade (48 -> 192); one other table differs by a row
(Cell junction organization `pools.csv`, the difference already seen between builds of identical settings).

Arms: LR92 with `--server DS_POOL_SUPPLY_REACH=material` and the DEFAULT `DS_CYCLE_CARRIER_RELEASE=listed`, on
curator, experimental and korkut, against the amendment 21 arms (LE92, solver-side `reaction`).

Expectations: TP53 reproduces the amendment 21 arm (within 10 curator calls; the solver setting also adds copies
no pool lists, so exact identity is not required); RAF is the only other pathway that can move, and any RAF change
is reported separately (specs/054: RAF is set aside from rule decisions); no call changes in the other 90 pathways.

## Amendment 23 (2026-12-01, written before its arms): the sole-producer hand-off

Traced (WNT): beta-catenin's route through the destruction complex has one hand-off Reactome leaves without a
`precedingEvent`: "Phosphorylation of APC component of the destruction complex" (R-HSA-195275) makes R-HSA-195297,
which "PP2A dephosphorylates AXIN, APC and CTNNB1" (R-HSA-3601585) consumes; the only curated link from 195275 goes
to the degradation branch (R-HSA-195280). The control build joined the two copies by entity identity. Every build
that follows curated links only (S92 onward, all the loop-free arms) leaves the consumed copy a starting complex,
which cuts the route and loses the specs/086 release pool: the generator logs 0 release pools for WNT there against
1 pool with 40 paths in the control. The wider rule of amendment 17 (`loop_free_wide`) did not reach it: the
consumed copy already has in-edges (its decomposition), and that rule adds an edge where the pool finders need one
node.

Rule, generator `LNG_IDENTITY_JOINS=loop_free_expression_sole` (branch `loop-free-186` at `a79595c`, four tests in
`tests/test_loop_free_joins.py`): a starting copy that a reaction reads as an `input`, whose in-edges (if any) are
all boundary rows, and whose entity (same stable id, variant choice included) exactly one other node of the pathway
is produced as, becomes that produced node, unless the produced node is reachable from it (edges the pool export
adds later counted). Its decomposition rows are dropped. Small molecules and pool nodes are left out; an entity
with two or more makers is never joined. Then `loop_free_expression` as before. On WNT alone: 25 merges (20 of
them R-HSA-195297), release pool back with 141 rows as in the control.

Build LS92 = LR92's settings with this mode. Arms: `--server DS_POOL_SUPPLY_REACH=material` on curator,
experimental and korkut, against the amendment 22 arms (LR92).

Expectations:
- WNT regains more than 50 curator cases (APC, AMER1 in both directions) and does not lose more than 10.
- No pathway loses more than 15 curator cases; every pathway that moves by more than 10 either way is listed with
  its merged entities, and the three largest are traced before any claim.
- Loop check (`loop_lengths_186.py`): no identity join on a loop, and nodes on loops longer than 20 do not rise by
  more than 5% over LR92.
- Fidelity (`fidelity_186.py`): no edge outside the database beyond the supplement's, as for S92.
- The merged entities are listed per pathway: each is a hand-off with a single maker and no `precedingEvent`, i.e.
  a candidate curation gap.
No gate; adoption is the maintainer's.

## Amendment 24 (2026-12-02, written before its arms; post hoc to amendment 23): the hand-off for complexes only

Amendment 23's korkut losses traced to the build (RAF 18, CD28 10): the merged starting copies there are single
protein forms whose one maker is the return leg of a cycle: AKT1/2/3 made again by "Dephosphorylation of AKT by
PP2A" and consumed by "PIP3 recruits AKT to the membrane"; RAF1 and BRAF released by "YWHAB dimer dissociates
from dephosphorylated RAF" and consumed by RAF dimerisation; MAPK1/3 made by "Cytosolic DUSPs dephosphorylate
MAPKs". The loop test let them through because the forward leg starts from another copy, so after the merge the
protein's whole supply was that return and upstream drugs reached its total (SRC inhibition read total AKT UP,
JAK inhibition read MEK and MAPK DOWN). The WNT case is different in kind: an intermediate complex that only the
pathway assembles.

Rule, generator `LNG_IDENTITY_JOINS=loop_free_expression_sole_complex` (`loop-free-186`): amendment 23's merge only
where the starting copy is a complex (two or more proteins, or components); a single protein form, modified or
not, keeps its starting copy, and free ubiquitin is left out. This drops 121 of amendment 23's 226 merges
(74 unmodified and 47 modified proteins) and the ubiquitin ones. Written after reading the korkut losses, so its
korkut result is not a test of it.

Build LC92 = LS92's settings with this mode. Arms as amendment 23, against LS92 and LR92.

Expectations: WNT keeps its gain over LR92 (at least +40 curator net, experimental +5); korkut returns to LR92's
RAF and CD28 calls (within 3); RUNX1 returns towards LR92 (its merges were RUNX1 itself, a protein; RUNX1:CBFB is a
complex and stays); no pathway loses more than 15 curator cases against LR92.

## Amendment 25 (2026-12-04, written before its arms): an entity-own depleter cannot de-repress, on LC92

DAXX knockout in TP53 (traced under amendment 21): the MDM2 dimers (R-HSA-6804933, R-HSA-6804936) deplete free MDM2
(R-HSA-6793669) through the ubiquitin pass; when the knockout empties the dimers, that depletion is released and free
MDM2 reads 7.8x, so the TP53 targets fall, where experiments (6 of 6) and curators (51 of 51) have no change. The
depleter is built from its own target. `DS_DEPLETION_OWN_PRODUCT=suppress_only_entity` (specs/060 amendment 1: a
depleter whose entity contains its target's entity cannot raise it) was measured on the pre-loop-free wiring and
not adopted (it lost the MDM2 knockout there, experimental -17). On LC92, TP53 only, direct solves scored with a
plain mean that reproduces the bench's call on every TP53 case for the default: curator 1,431 -> 1,446,
experimental 165 -> 168; DAXX knockout 0 -> 47 of 51 (experimental 0 -> 5 of 6); MDM2 and MDM4 unchanged in both
directions; CHEK2 knockout 11 -> 3 of 51; every solve converges. That trial is why this arm is run, so TP53's gain
is not a test of it.

Arms: LC92 with `--server DS_POOL_SUPPLY_REACH=material --server DS_DEPLETION_OWN_PRODUCT=suppress_only_entity` on
curator, experimental and korkut, against the amendment 24 arms (the default `suppress_only_source`).

Expectations (the other 91 pathways are the test):
- outside TP53, curator fixed is at least broken, and no pathway loses more than 10;
- TGF-beta does not lose (specs/060 amendment 1 had it gain there);
- experimental does not fall, MDM2 knockout cases in every pathway stay as they are;
- korkut within 20 of the amendment 24 arm.
The solve reports `own_entity_depletions`; the count is recorded. No gate; adoption is the maintainer's.

## Amendment 26 (2026-12-04, written before its build): a glyph with several makers follows the precedingEvent

From the trace of LC92 against the control (research.md, same date): 404 of the 530 curator cases LC92 loses are
cases the control cannot route, and for 390 of them the first hand-off the control does not make is a DRAWN link
with no `precedingEvent`, through a glyph that more than one reaction outputs (the TP53 tetramer made by
tetramerisation, by USP7 and by the p14-ARF release; cyclin E:p-T160-CDK2; Ku). The generator's diagram connectivity
pairs every reaction that outputs a glyph with every reaction that reads it.

Rule, generator `LNG_DIAGRAM_MULTI_MAKER=pe_only` (default `all`; branch `loop-free-186`, four tests in
`tests/test_diagram_connectivity.py`): a pair drawn only through a glyph that two or more reactions output is
added to the connection table only if Reactome has a `precedingEvent` for it. A pair drawn through a glyph with a
single maker is followed as before. Drawn activator / inhibitor links (`LNG_DIAGRAM_REGULATORS`) are not changed.

Build LM92 = LC92's settings plus the flag. Arms: `--server DS_POOL_SUPPLY_REACH=material` on curator, experimental
and korkut, against LC92 and against the control.

Expectations:
- at least 250 of the 404 "control no route, LC92 route" losses return (the TP53 and Mitotic G1 rows; RUNX1's
  hand-off may be a single-maker glyph and then stays);
- unknown, and the reason this is a measurement: whether the TP53-MDM2 feedback and the WNT release pool, which
  the drawn links closed, survive. If MDM2 knockout / over-expression in TP53 or APC / AMER1 in WNT fall back to
  their S92 state, the rule cuts too much and that is the result;
- experimental does not fall below LC92's 624; korkut within 30 of 8,512;
- loops: nodes on loops over 20 do not rise; fidelity: no `precedingEvent` hand-off newly unjoined (the rule drops
  only drawn pairs), drawn links unjoined rises by the number dropped, which is reported.
No gate; adoption is the maintainer's. Whether a shared glyph is meant as a hand-off is a question for a curator.

## Amendment 27 (2026-12-04, written before its arms): starting entities absent at rest, from the curation table

Adam (2026-12-04): the curators are too busy to ask; use a hand-made list and the literature pipeline, and store
why each thing is added. `curation/annotations.tsv` is that store. Its `absent_at_rest` rows name a gene whose
product is not there in a pathway's reference state, with citations. One row so far: p14-ARF (CDKN2A) in the TP53
pathway.

Bench `DS_ABSENT_AT_REST=<table>` (default empty; `bench/benchmark_vs_mpbiopath.py`, pinned by
`bench/test_absent_at_rest_186.py`): in a listed pathway every solve also holds the listed genes' starting copies
(the benchmark's own pins for that gene) at 0, a perturbation of the gene itself overriding that, and a readout's
fold is taken against the pathway's rest solve, the one that holds only them. It cannot be combined with
`DS_REFERENCE`. A listed gene with no pinnable copy stops the run. The korkut bench does not read it.

The TP53 trial that preceded this (direct solves, research.md): curator 1,431 -> 1,469, experimental 165 -> 164.

Arms: LC92 with `--server DS_POOL_SUPPLY_REACH=material --bench DS_ABSENT_AT_REST=curation/annotations.tsv` on
curator and experimental, against the amendment 24 arms.

Expectations: the bench reproduces the trial on TP53 (curator +38 within 5, experimental within 2 of -1); no call
changes in any other pathway (one row, one pathway); the rest solve converges. This is a check that the option
does what the trial did, not a test of the idea: with one row it has one pathway to act on. The idea is tested
when the table has rows in several pathways.

## Amendment 28 (2026-12-22, written before its arm): the absent-at-rest rows on the wiring that is served

Amendment 27 measured the curation table only on the loop-free build (LC92), which is a development branch. The
table now has three `absent_at_rest` rows, all in the TP53 pathway and all hand-checked against the literature:
p14-ARF (C001), FOS (C006) and SGK1 (C007). Whether they help on the wiring we serve has not been measured.

Arm: the control build `20261128-2057_0000599_g92_186b` with no server override and
`--bench DS_ABSENT_AT_REST=curation/annotations.tsv`, curator and experimental, against the control's own run
(`g92_186b`: curator 21,249 of 23,511, experimental 643 of 849).

Expectations, written before the run: only TP53 cases move (three rows, one pathway); curator gains, of the order
of the LC92 trial's +44 but possibly smaller, since the control wiring routes fewer of the affected readouts;
experimental within 2 of 0. Reading: TP53 is a tuning pathway and the rows were chosen by reading its errors, so
a gain here is in-sample and says only that the option carries over to the served wiring. It is not a test of the
idea, which still needs rows in pathways whose errors were not read first. A curator loss, or an experimental loss
of more than 2, counts against using the table on this wiring.
