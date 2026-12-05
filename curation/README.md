# Curation record: what is added to Reactome's annotation, and why

Everything the model uses that is NOT a reaction, participant, `precedingEvent` or diagram link in Reactome is
listed here with its evidence. Nothing in this folder changes a default by being listed: an entry is used only by
a build or benchmark option that names the table, and each entry says where its effect was measured.

`annotations.tsv`, one row per statement:

| column | meaning |
|---|---|
| id | stable identifier, `C` + number; never reused |
| kind | `absent_at_rest` (a starting entity that is not there unless something induces it), `handoff` (a product read by a reaction with no `precedingEvent`), `regulation` (a regulation stated in text, not in the event graph), `context_dependent` (published results disagree or depend on cell type: recorded so it is not re-derived, used by nothing) |
| pathway | the pathway the statement is about (the same protein can be conditional in one pathway and constitutive in another) |
| subject | stable ids of the entities or reactions |
| gene | for `absent_at_rest`: the gene symbol, as the benchmark names it; its starting copies are what is held absent |
| statement | the claim, in one sentence |
| evidence | citations a reader can open (PMID / PMC / DOI); more than one where they disagree |
| origin | `manual-literature` (read by hand), `reactome-text` (a reaction or pathway summation), `pipeline` (the literature pipeline: citation and verdict only, no pipeline detail) |
| status | `proposed` (not used by any default), `adopted` (a default uses it; the spec is named), `no_action` |
| measured | the spec section where its effect was measured, or blank |
| added | date |

Rules: an entry without a citation is not added. A `proposed` entry may be used by a measurement arm, never by a
default. Tables that already exist are referenced here, not copied: the three summation regulations
(`LNG_SUMMATION_REGULATIONS`, specs/102) and the candidate hand-offs without a `precedingEvent`
(`specs/186-curated-handoffs/candidate_curation_gaps.tsv`).
