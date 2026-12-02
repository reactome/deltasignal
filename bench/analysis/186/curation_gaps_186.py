#!/usr/bin/env python3
"""specs/186 amendment 24: the sole-producer hand-offs of a build, as a list a curator can read.

Each row is an entity that one reaction of the pathway makes and another consumes, with no `precedingEvent` and
no drawn link between the two reactions (the generator joined them under LNG_IDENTITY_JOINS=..._sole_complex): a
candidate missing `precedingEvent`. Reads the merges from the build's generate.log and the wiring from its files;
names come from Neo4j.

Usage (generator's Python, NEO4J_PASSWORD in the environment): curation_gaps_186.py BUILD_DIR OUT.tsv
"""
import csv
import os
import re
import sys
from collections import defaultdict

from py2neo import Graph


def merged_entities(build):
    out, cur = defaultdict(set), None
    for line in open(f"{build}/generate.log"):
        m = re.search(r"Generating logic network for pathway (R-HSA-\d+): (\S+)", line)
        if m:
            cur = (m.group(1), m.group(2))
        m = re.search(r"Sole-producer hand-offs.*entities: (.*)", line)
        if m and cur and m.group(1).strip():
            out[cur] |= {e.split(" x")[0] for e in m.group(1).strip().split(", ")}
    return out


def wiring(pdir, entities):
    st = {r["uuid"]: r["stable_id"] for r in csv.DictReader(open(f"{pdir}/stid_to_uuid_mapping.csv"))}
    base = lambda u: st.get(u, "").split("::")[0]
    makers, readers = defaultdict(set), defaultdict(set)
    for e in csv.DictReader(open(f"{pdir}/logic_network.csv")):
        if e["edge_type"] == "output" and base(e["target_id"]) in entities:
            makers[base(e["target_id"])].add(base(e["source_id"]))
        elif e["edge_type"] in ("input", "catalyst") and base(e["source_id"]) in entities:
            readers[base(e["source_id"])].add(base(e["target_id"]))
    return makers, readers


def main(build, out):
    g = Graph(os.environ.get("NEO4J_URL", "bolt://localhost:7687"), auth=("neo4j", os.environ.get("NEO4J_PASSWORD", "")))
    rows, ids = [], set()
    for (pid, pname), ents in sorted(merged_entities(build).items()):
        makers, readers = wiring(f"{build}/{pid}", ents)
        for ent in sorted(ents):
            for mk in sorted(makers[ent]):
                for rd in sorted(readers[ent] - {mk}):
                    rows.append([pid, pname, ent, mk, rd])
                    ids |= {ent, mk, rd}
    names = {r["s"]: r["n"] for r in g.run("MATCH (x:DatabaseObject) WHERE x.stId IN $ids RETURN x.stId AS s, "
                                           "x.displayName AS n", ids=sorted(ids)).data()}
    linked = {(r["a"], r["b"]) for r in g.run(
        "MATCH (b:ReactionLikeEvent)-[:precedingEvent]->(a:ReactionLikeEvent) WHERE a.stId IN $ids AND b.stId IN $ids "
        "RETURN a.stId AS a, b.stId AS b", ids=sorted(ids)).data()}
    with open(out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["pathway_id", "pathway", "entity", "entity_name", "made_by", "made_by_name", "consumed_by",
                    "consumed_by_name", "precedingEvent_in_db"])
        for pid, pname, ent, mk, rd in rows:
            w.writerow([pid, pname, ent, names.get(ent, ""), mk, names.get(mk, ""), rd, names.get(rd, ""),
                        int((mk, rd) in linked)])
    n_gap = sum(1 for _, _, _, mk, rd in rows if (mk, rd) not in linked)
    print(f"{len(rows)} maker -> consumer pairs over {len({(r[0], r[2]) for r in rows})} entities in "
          f"{len({r[0] for r in rows})} pathways; {n_gap} without a precedingEvent in the database")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
