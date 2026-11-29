#!/usr/bin/env python3
"""specs/186 stage 1b: one row per pooled input of every reaction that reads a pool, from the build alone.

For each `<stId>::pool` node a reaction reads: how many variant nodes feed it, how many of those some reaction makes,
how many are starting copies (no producer; built from their proteins or invented for the pool), and how many are fed
only by identity edges. For each reaction: its copies, and outputs nothing reads.

Usage: cap_table_186.py BUILD OUT_TSV [CAPS_JSON]
"""
import csv
import glob
import json
import sys
from collections import Counter, defaultdict

BUILD, OUT = sys.argv[1], sys.argv[2]
caps = {r["reaction"]: r["step"] for r in json.load(open(sys.argv[3]))} if len(sys.argv) > 3 else None
names = {r["id"]: r["pathway_name"] for r in csv.DictReader(open(f"{BUILD}/pathways.tsv"), delimiter="\t")}
rows, dead = [], []
for nf in sorted(glob.glob(f"{BUILD}/R-HSA-*/nodes.csv")):
    d = nf.rsplit("/", 1)[0]
    pw = d.rsplit("/", 1)[1]
    rx = {r["uuid"]: r["diagram_entity_id"] for r in csv.DictReader(open(nf)) if r["node_kind"] == "reaction"}
    sid = {r["uuid"]: r["stable_id"] for r in csv.DictReader(open(f"{d}/stid_to_uuid_mapping.csv"))}
    inn, out = defaultdict(list), defaultdict(list)
    for f in ("logic_network.csv", "boundary_edges.csv"):
        try:
            for e in csv.DictReader(open(f"{d}/{f}")):
                inn[e["target_id"]].append((e["edge_type"], e["source_id"]))
                out[e["source_id"]].append((e["edge_type"], e["target_id"]))
        except FileNotFoundError:
            pass
    copies = Counter(rx.values())
    seen = set()
    for pool, s in sid.items():
        if not s.endswith("::pool"):
            continue
        readers = sorted({(rx[t], et) for et, t in out[pool] if t in rx})
        feeders = [u for et, u in inn[pool] if et == "variant_pool"]
        made = sum(any(et == "output" for et, _ in inn[u]) for u in feeders)
        split = sum(not any(et == "output" for et, _ in inn[u]) and any(et == "variant_split" for et, _ in inn[u]) for u in feeders)
        built = sum(not any(et in ("output", "variant_split") for et, _ in inn[u]) and bool(inn[u]) for u in feeders)
        bare = sum(not inn[u] for u in feeders)
        for r, role in readers:
            if caps is not None and r not in caps:
                continue
            rows.append({"pathway": names.get(pw, pw), "reaction": r, "step": (caps or {}).get(r, ""), "copies": copies[r], "role": role,
                         "pooled": s[:-6], "variants": len(feeders), "made": made, "fed_by_split": split,
                         "start_built": built, "start_bare": bare})
            seen.add(r)
    for r in sorted(seen):
        for c in (u for u, v in rx.items() if v == r):
            for et, o in out[c]:
                if et == "output" and not out[o]:
                    dead.append((names.get(pw, pw), r, sid[o]))
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print(len(rows), "pooled inputs of", len({(r["pathway"], r["reaction"]) for r in rows}), "reactions in", len({r["pathway"] for r in rows}), "pathways")
mixed = [r for r in rows if r["made"] and r["made"] < r["variants"]]
print("pools mixing made and unmade variants:", len(mixed), "| all made:", sum(r["made"] == r["variants"] for r in rows),
      "| none made:", sum(r["made"] == 0 for r in rows))
print("in mixed pools, median share made:", sorted(r["made"] / r["variants"] for r in mixed)[len(mixed) // 2] if mixed else None)
print("starting variants: built from proteins", sum(r["start_built"] for r in rows), "| bare (nothing feeds them)", sum(r["start_bare"] for r in rows))
print("outputs of these reactions that nothing reads:", len(dead), Counter(p for p, _, _ in dead).most_common(6))
