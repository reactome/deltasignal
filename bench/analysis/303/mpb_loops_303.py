#!/usr/bin/env python3
"""Issue #303: which loops did the MP-BioPath curators BREAK by hand, and which did they LEAVE?

For each pathway of the publication repository that has an unedited export (`reactome_exports/`), an edited
network (`pathways/`) and a hand-edit file (`QA/*_changes.tsv`):

- loops are the strongly connected components (two or more nodes) of the unedited export;
- a loop is KEPT if at least 90% of its nodes are still on a loop in the edited network, BROKEN if none is,
  PARTLY otherwise;
- for each loop, the hand edits with both ends inside it are listed (deleted / added, by sign).

Node ids are Reactome database ids (the export gives one node per entity per compartment, so a loop here can be a
same-id artefact our per-position copies do not have; this is a source of ideas, not ground truth).

Usage: mpb_loops_303.py REPO_DIR OUT_TSV [NAME_MAP]
  REPO_DIR  ~/gitroot/mp-biopath-test-neo4j-generated-pathways/PathwayAnalysis
  NAME_MAP  db id -> name table (default ~/gitroot/mp-biopath-pathways/db_id_to_name_mapping.txt)
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "186"))
from loop_lengths_186 import components, shortest_loops  # noqa: E402


def read_net(path):
    edges = []
    with open(path) as f:
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 4 and p[0] and p[1]:
                edges.append((p[0], p[1], p[2], p[3]))
    return edges


def loops_of(edges):
    adj = defaultdict(set)
    for a, b, _, _ in edges:
        adj[a].add(b)
    comps = components(sorted(set(adj) | {t for ts in adj.values() for t in ts}), adj)
    return comps, adj


def main():
    repo, out = Path(sys.argv[1]), sys.argv[2]
    name_file = Path(sys.argv[3]) if len(sys.argv) > 3 else Path.home() / "gitroot/mp-biopath-pathways/db_id_to_name_mapping.txt"
    names = {}
    if name_file.exists():
        for ln in open(name_file, errors="replace"):
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 2:
                names[p[0]] = p[1]
    rows, tot = [], Counter()
    for chg in sorted((repo / "QA").glob("*_changes.tsv")):
        stem = chg.name[:-len("_changes.tsv")]
        exp, edi = repo / "reactome_exports" / f"{stem}.tsv", repo / "pathways" / f"{stem}.tsv"
        if not exp.exists() or not edi.exists():
            continue
        e0, e1 = read_net(exp), read_net(edi)
        c0, adj0 = loops_of(e0)
        c1, _ = loops_of(e1)
        still = set().union(*c1) if c1 else set()
        changes = []
        with open(chg) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                changes.append((r.get("source", ""), r.get("destination", ""), r.get("interaction type", ""),
                                (r.get("action") or "").strip(), (r.get("comment") or "").strip()))
        tot["pathways"] += 1
        tot["cyclic_export"] += sum(len(c) for c in c0)
        tot["cyclic_edited"] += len(still)
        for comp in sorted(c0, key=len, reverse=True):
            s = set(comp)
            kept = len(s & still)
            status = "KEPT" if kept >= 0.9 * len(s) else "BROKEN" if kept == 0 else "PARTLY"
            sl = shortest_loops(comp, adj0)
            dele = [c for c in changes if c[3] == "delete" and c[0] in s and c[1] in s]
            add = [c for c in changes if c[3] == "add" and c[0] in s and c[1] in s]
            tot[status] += 1
            tot[f"{status}_nodes"] += len(s)
            rows.append({"pathway": stem, "loop_nodes": len(s), "longest_shortest_loop": max(sl.values()),
                         "still_cyclic": kept, "status": status, "deleted_inside": len(dele),
                         "deleted_negative": sum(c[2] == "-1" for c in dele), "added_inside": len(add),
                         "added_negative": sum(c[2] == "-1" for c in add),
                         "examples": " | ".join(sorted({names.get(n, n)[:40] for n in comp})[:6]),
                         "deleted_examples": " | ".join(f"{names.get(a, a)[:28]} -> {names.get(b, b)[:28]}"
                                                        for a, b, *_ in dele[:4])})
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"pathways with export, edited network and edit file: {tot['pathways']}")
    print(f"cyclic nodes: export {tot['cyclic_export']}, edited {tot['cyclic_edited']}")
    for s in ("KEPT", "PARTLY", "BROKEN"):
        rs = [r for r in rows if r["status"] == s]
        print(f"{s}: {len(rs)} loops, {sum(r['loop_nodes'] for r in rs)} nodes; sizes "
              f"{sorted((r['loop_nodes'] for r in rs), reverse=True)[:12]}; longest shortest loop "
              f"{max((r['longest_shortest_loop'] for r in rs), default=0)}; with a hand deletion inside: "
              f"{sum(1 for r in rs if r['deleted_inside'])}")
    by_len = defaultdict(Counter)
    for r in rows:
        k = "2-4" if r["longest_shortest_loop"] <= 4 else "5-8" if r["longest_shortest_loop"] <= 8 else "9-20" if r["longest_shortest_loop"] <= 20 else "21+"
        by_len[k][r["status"]] += 1
    print("by the loop's length (longest shortest loop through a node):")
    for k in ("2-4", "5-8", "9-20", "21+"):
        print(f"  {k}: {dict(by_len[k])}")


if __name__ == "__main__":
    main()
