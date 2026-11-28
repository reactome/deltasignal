"""Curated hand-offs in a build: for every precedingEvent pair (P -> F) of one pathway and every entity P outputs and F
uses (input, catalyst or regulator) under the same stable id, is some node a P copy makes joined to some F copy,
directly or through identity edges only? Read-only. Usage: handoff.py BUILD OUT_TSV [CAPS_JSON]"""
import csv, glob, json, sys
from collections import defaultdict, Counter
from py2neo import Graph
BUILD, OUT = sys.argv[1], sys.argv[2]
caps = {r["reaction"]: r["step"] for r in json.load(open(sys.argv[3]))} if len(sys.argv) > 3 else {}
g = Graph("bolt://localhost:7687", auth=("neo4j", ""))
IDENT = {"variant_split", "variant_pool", "set_member", "specialization"}
Q = """UNWIND $rids AS rid MATCH (f:ReactionLikeEvent {stId: rid})-[:precedingEvent]->(p:ReactionLikeEvent)
WHERE p.stId IN $rids
MATCH (p)-[:output]->(e:PhysicalEntity)
WITH f, p, e,
 EXISTS((f)-[:input]->(e)) AS i,
 EXISTS((f)-[:catalystActivity]->()-[:physicalEntity]->(e)) AS c,
 EXISTS((f)-[:regulatedBy]->()-[:regulator]->(e)) AS r
WHERE i OR c OR r
RETURN p.stId AS p, f.stId AS f, e.stId AS e, e.schemaClass AS cls, i, c, r"""
MEM = "UNWIND $es AS s MATCH (e:DatabaseObject {stId: s})-[:hasMember|hasCandidate*1..6]->(m) RETURN s, collect(DISTINCT m.stId) AS ms"
rows = []
for nf in sorted(glob.glob(f"{BUILD}/R-HSA-*/nodes.csv")):
    d = nf.rsplit("/", 1)[0]; pw = d.rsplit("/", 1)[1]
    rx = {r["uuid"]: r["diagram_entity_id"] for r in csv.DictReader(open(nf)) if r["node_kind"] == "reaction"}
    sid = {r["uuid"]: r["stable_id"] for r in csv.DictReader(open(f"{d}/stid_to_uuid_mapping.csv"))}
    made, used, ident = defaultdict(set), defaultdict(lambda: defaultdict(set)), defaultdict(set)
    for e in csv.DictReader(open(f"{d}/logic_network.csv")):
        s, t, et = e["source_id"], e["target_id"], e["edge_type"]
        if et == "output" and s in rx:
            made[rx[s]].add(t)
        elif et in ("input", "catalyst", "regulator") and t in rx:
            used[rx[t]][et].add(s)
        elif et in IDENT:
            ident[s].add(t)
    pairs = g.run(Q, rids=sorted(set(rx.values()))).data()
    mem = {r["s"]: set(r["ms"]) for r in g.run(MEM, es=sorted({r["e"] for r in pairs})).data()}
    def is_e(u, e):
        base = sid.get(u, "").replace("::pool", "").split("::variant::")[0]
        return base == e or base in mem.get(e, ())
    for r in pairs:
        start = {u for u in made[r["p"]] if is_e(u, r["e"])}
        reach, frontier = set(start), set(start)
        for _ in range(4):
            frontier = {t for u in frontier for t in ident[u]} - reach
            reach |= frontier
        for role, flag in (("input", r["i"]), ("catalyst", r["c"]), ("regulator", r["r"])):
            if not flag:
                continue
            users = used[r["f"]][role]
            # an input pooled by specs/036 or the cap reaches F through a pool: any node feeding F's users by identity
            ok = bool(reach & users)
            rows.append({"pathway": pw, "preceding": r["p"], "following": r["f"], "entity": r["e"], "class": r["cls"],
                         "role": role, "connected": int(ok), "made_nodes": len(start), "f_copies_built": int(r["f"] in used),
                         "p_cap_step": caps.get(r["p"], 0), "f_cap_step": caps.get(r["f"], 0)})
    print(pw, len(pairs), flush=True)
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
tot = Counter(); bad = Counter()
for r in rows:
    k = (r["role"], r["p_cap_step"], r["f_cap_step"]); tot[k] += 1; bad[k] += 1 - r["connected"]
print("role, P cap step, F cap step: not connected / all")
for k in sorted(tot):
    print(" ", k, bad[k], "/", tot[k])
print("TOTAL", sum(bad.values()), "/", sum(tot.values()))
