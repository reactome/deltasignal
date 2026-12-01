#!/usr/bin/env python3
"""Issue #303: the curators' in-loop cuts, mapped onto one of our builds.

For every hand deletion of an edge "reaction -> entity" that lies inside a loop of the unedited export (the way
the curators broke most loops, specs/034), find the same output in our network (copies of the reaction writing a
node of that entity; ids map as R-HSA-<dbId>) and say where it stands:
  absent           our network has no such output (the reaction or entity is not there, or is written differently)
  not on a loop    present, and no copy of it lies on a loop: our per-position copies already separate it
  on a loop        present on a loop; then whether the solver is told about it: the written node is a pool state or
                   intermediate (pools.csv), a carrier-loop free form (carrier_loops.csv), or neither

Usage: mpb_cuts_303.py REPO_DIR BUILD_DIR CATALOG_LIST OUT_TSV
"""
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "186"))
import mpb_loops_303 as m  # noqa: E402
from loop_lengths_186 import components  # noqa: E402


def dbid(n):
    x = re.findall(r"(\d+)(?:_RLE|_AND|_OR)?$", n)
    return x[0] if x else None


def main():
    repo, build, plist, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
    name_to_id = {}
    for ln in open(plist):
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.rstrip("\n").split("\t")
        if len(p) >= 2 and p[0] != "id":
            name_to_id[p[1]] = p[0]
    rows, tot = [], Counter()
    for chg in sorted((repo / "QA").glob("*_changes.tsv")):
        stem = chg.name[:-len("_changes.tsv")]
        exp = repo / "reactome_exports" / f"{stem}.tsv"
        pid = name_to_id.get(stem)
        if not exp.exists() or not pid or not (build / pid / "logic_network.csv").exists():
            continue
        comps, _ = m.loops_of(m.read_net(exp))
        comp_of = {n: i for i, c in enumerate(comps) for n in c}
        pdir = build / pid
        stid = {r["uuid"]: r["diagram_entity_id"] for r in csv.DictReader(open(pdir / "nodes.csv"))}
        E = []
        for f in ("logic_network.csv", "boundary_edges.csv"):
            E += list(csv.DictReader(open(pdir / f)))
        adj = defaultdict(set)
        for e in E:
            adj[e["source_id"]].add(e["target_id"])
        oc = {n: i for i, c in enumerate(components(sorted(set(adj) | {t for ts in adj.values() for t in ts}), adj)) for n in c}
        pool = {r["node_uuid"] for r in csv.DictReader(open(pdir / "pools.csv"))}
        free = {r["free_uuid"] for r in csv.DictReader(open(pdir / "carrier_loops.csv"))}
        outs = defaultdict(list)                       # (reaction stId, entity stId base) -> [(rx node, entity node)]
        for e in E:
            if e["edge_type"] == "output":
                outs[(stid.get(e["source_id"], ""), stid.get(e["target_id"], "").split("::")[0])].append(
                    (e["source_id"], e["target_id"]))
        edits = list(csv.DictReader(open(chg), delimiter="\t"))
        # a deletion whose source is added back to the same entity (usually: removed from the entity's AND/OR
        # decomposition node and attached to the entity itself) is a REWIRE, not a cut
        added = {(r.get("source", ""), dbid(r.get("destination", ""))) for r in edits
                 if (r.get("action") or "").strip() == "add"}
        for r in edits:
            if (r.get("action") or "").strip() != "delete":
                continue
            a, b = r.get("source", ""), r.get("destination", "")
            if (a, dbid(b)) in added:
                tot["(rewired, not cut)"] += 1
                continue
            if a not in comp_of or comp_of.get(b) != comp_of[a]:
                continue
            ra, eb = dbid(a), dbid(b)
            if not ra or not eb or "_RLE" not in a and not a.isdigit():
                continue
            ours = outs.get((f"R-HSA-{ra}", f"R-HSA-{eb}"), []) or outs.get((f"R-HSA-{ra}", f"R-ALL-{eb}"), [])
            if not ours:
                # the cut may be reaction -> a set-decomposition node of entity b; skip non-reaction sources
                if not any(k[0] == f"R-HSA-{ra}" for k in outs):
                    continue                            # the source is not a reaction of ours: not this kind of cut
                where = "absent"
            elif not any(x in oc and oc.get(y) == oc[x] for x, y in ours):
                where = "not on a loop"
            else:
                on = [y for x, y in ours if x in oc and oc.get(y) == oc[x]]
                where = ("on a loop: pool state" if any(y in pool for y in on) else
                         "on a loop: carrier free form" if any(y in free for y in on) else "on a loop: not in a table")
            tot[where] += 1
            rows.append({"pathway": stem, "pathway_id": pid, "reaction": f"R-HSA-{ra}", "entity": f"R-HSA-{eb}",
                         "ours": where, "copies": len(ours)})
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pathway", "pathway_id", "reaction", "entity", "ours", "copies"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"in-loop 'reaction -> entity' cuts in pathways we build: {len(rows)} in {len({r['pathway'] for r in rows})} pathways")
    for k, v in tot.most_common():
        print(f"  {k}: {v}")
    by = defaultdict(Counter)
    for r in rows:
        by[r["pathway"]][r["ours"]] += 1
    for p in sorted(by, key=lambda p: -sum(by[p].values()))[:14]:
        print(f"  {p[:46]}: {dict(by[p])}")


if __name__ == "__main__":
    main()
