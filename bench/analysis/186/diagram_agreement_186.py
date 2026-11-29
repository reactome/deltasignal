#!/usr/bin/env python3
"""specs/186 amendment 3: do the pathway diagrams and `precedingEvent` agree, in both directions?

Per pathway of a list:
- every drawn link (a producer's output glyph that a consumer draws as input, catalyst, activator or inhibitor),
  split by whether the pair is also a `precedingEvent`;
- every `precedingEvent` pair inside the pathway, split by: drawn; not drawn although the preceding reaction's
  output is the follower's input, catalyst or regulator in the database (the diagram uses separate glyphs, or a
  reaction is not on the covering diagram); no shared entity at all (an ordering, not a hand-off).

Run with the generator's Python and LOGIC_NETWORK_GENERATOR on the path:
  LNG_DIAGRAM_DIR=<dir> diagram_agreement_186.py PATHWAY_LIST OUT_TSV
"""
import csv
import json
import os
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, os.environ.get("LOGIC_NETWORK_GENERATOR", str(Path.home() / "gitroot" / "logic-network-generator")))
from src import diagram_connectivity as dc  # noqa: E402
from src.neo4j_connector import get_graph  # noqa: E402

FLOW, REG = ("inputs", "catalysts"), ("activators", "inhibitors")
SHARED = """
MATCH (p:Pathway {stId: $pid})-[:hasEvent*]->(f:ReactionLikeEvent)-[:precedingEvent]->(pre:ReactionLikeEvent)
WHERE (p)-[:hasEvent*]->(pre)
WITH DISTINCT pre, f
OPTIONAL MATCH (pre)-[:output]->(e:PhysicalEntity)
WHERE (f)-[:input]->(e) OR (f)-[:catalystActivity]->(:CatalystActivity)-[:physicalEntity]->(e)
   OR (f)-[:regulatedBy]->(:Regulation)-[:regulator]->(e)
RETURN pre.stId AS pre, f.stId AS fol, count(e) AS shared
"""


def diagram_reactions(pid):
    d = dc._covering_diagram_stid(pid)
    if not d:
        return set()
    graph = json.loads((dc._diagram_dir() / f"{d}.graph.json").read_text())
    layout = json.loads((dc._diagram_dir() / f"{d}.json").read_text())
    drawn = {e.get("reactomeId") for e in layout.get("edges", [])}
    return {e["stId"] for e in graph.get("edges", []) if e.get("stId") and e["dbId"] in drawn}


def main():
    plist, out = sys.argv[1:3]
    pids = [ln.split("\t")[0].strip() for ln in open(plist) if ln.strip() and not ln.startswith("#")]
    pids = [p if p.startswith("R-") else f"R-HSA-{p}" for p in pids if p.lower() not in ("pathway_id", "stid", "id")]
    rows, tot = [], Counter()
    for pid in pids:
        flow = dc.diagram_shared_product_pairs(pid, roles=FLOW)
        reg = dc.diagram_shared_product_pairs(pid, roles=REG)
        on_diagram = diagram_reactions(pid)
        pe = {(r["pre"], r["fol"]): r["shared"] for r in get_graph().run(SHARED, pid=pid).data()}
        drawn = flow | reg
        r = {"pathway": pid, "has_diagram": int(bool(on_diagram)),
             "drawn_flow": len(flow), "drawn_flow_is_pe": len(flow & set(pe)),
             "drawn_reg": len(reg - flow), "drawn_reg_is_pe": len((reg - flow) & set(pe)),
             "pe": len(pe), "pe_drawn": len(set(pe) & drawn),
             "pe_shared_not_drawn": sum(1 for k, n in pe.items() if n and k not in drawn),
             "pe_shared_not_drawn_both_on_diagram": sum(1 for k, n in pe.items() if n and k not in drawn
                                                        and k[0] in on_diagram and k[1] in on_diagram),
             "pe_no_shared_entity": sum(1 for k, n in pe.items() if not n and k not in drawn)}
        rows.append(r)
        for k, v in r.items():
            if k != "pathway":
                tot[k] += v
        print(r, flush=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print("TOTAL", dict(tot))
    full = sum(1 for r in rows if r["has_diagram"] and r["drawn_flow"] == r["drawn_flow_is_pe"]
               and r["pe_shared_not_drawn"] == 0)
    print(f"pathways with a diagram: {tot['has_diagram']} of {len(rows)}; agreeing fully in both directions: {full}")


if __name__ == "__main__":
    main()
