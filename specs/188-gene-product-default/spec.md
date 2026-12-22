# specs/188: gene-to-product pairing adopted as the generator default; everything rebuilt on it

**Decision (Adam, 2026-12-22):** make the pairing the generator default and redo everything on the new networks.
Generator `LNG_GENE_PRODUCT_BINDING` is on by default since logic-network-generator #133 (main `7d43d06`).
The rule and its measurement are specs/186 amendment 2: where a reaction's one input is a set of two or more genes,
each gene gets its own copies, which read that gene and write only the outputs it encodes. Curator held-out 56 fixed /
0 broken (Interferon alpha/beta 48, Interferon gamma 4, NOTCH1 4), tuning 0, experimental 0, korkut 1 fixed / 9
broken (total AKT under the AKT inhibitor in IL-4/IL-13: the drug's pins include the AKT1 gene of a 12-gene set).

Not changed (Adam, same day): Interferon gamma's remaining 70 false alarms come from one reaction whose promoter
complex holds a placeholder instead of the gene set. No rule or supplement is written for one reaction; the cases
stay counted as errors and the item is kept on the private annotation list.

## What is rebuilt, in order (written before the builds finish)

1. **Benchmark build**: the 92 pathways on Release 98 from generator main. Check, not a test: it must reproduce the
   branch build `20261222-1130_8f28d1a_gp92` (curator 21,249 of 23,511; experimental 643 of 849; korkut 8,490 of
   10,469 scored) call for call, as that build reproduced the November flagged build `20261128-2057_0000599_g92_186b`
   (0 differing calls, 0 differing values on all three axes, solver `0d1d1c95`).
2. **Top-level build** (28 pathways): Lun 2019 (specs/180 protocol) and the HPN-DREAM stimuli (specs/184) re-scored and
   reported beside the `20261126-2322_d6d026b_top98` figures. Reported, no gate: the adoption decision is made; a
   change here is recorded whatever it is.
3. **Source pathways** (33) and the ten lead composites.
4. **Served tables**, each re-derived on the new build by its own spec's recipe before the serving switch: the scope
   statement (specs/143), the confidence table (specs/146), fold ranges (specs/155), fragility (specs/157, the
   20-variant ensemble), the leads table (specs/149, specs/152). The API keeps serving
   `20261120-r98fix-plus-leads-src` until all five are ready; the switch itself is confirmed with Adam.

## Expectations, written before the results

- Step 1: identical to the branch build. Any differing call is a defect to trace before going on.
- Step 2: the pairing touches expression reactions with gene-set inputs; Lun and HPN readouts are phospho-sites, so I
  expect few calls to move (under 1% of scored cases on each). More than that is traced.
- Step 4: curator held-out in release moves by the 56 fixed cases; class cells of the confidence and fold tables move
  slightly; the leads table's rate classes are expected unchanged (3 measured, 13 unrated).

## Open, recorded

- The korkut loss is the drug pin rule (a drug pins its target's gene node, so it acts as a knockout). Not changed
  here; a separate question.
