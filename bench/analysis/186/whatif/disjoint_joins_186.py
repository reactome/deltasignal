#!/usr/bin/env python3
"""specs/186 amendment 15 (what-if, no rebuild): which identity joins connect parts of the graph that the curated
links leave DISJOINT, and which join parts already connected (Adam, 2026-11-30)?

An identity join here is a boundary `assembly` (or `set_member`) edge whose source is a copy some reaction
produces: a produced protein made a component of a starting complex. The BASE graph is the network without those
joins and without depletion edges. Its weakly connected components are the "parts".

Per pathway: joins by (parts differ / same part) x (source made by gene expression / by another reaction); for
same-part joins whether the source already reached the target (a shortcut) ; whether the cross-part joins, taken
as arrows between parts, contain a cycle (part A feeds B and B feeds A); and loop lengths with only the
cross-part joins kept.

Run with the generator's Python: disjoint_joins_186.py BUILD_DIR PATHWAY [PATHWAY ...]
"""
import csv
import os
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, os.environ.get("LOGIC_NETWORK_GENERATOR", str(Path.home() / "gitroot" / "logic-network-generator")))
import loop_lengths_186 as ll  # noqa: E402
from src.logic_network_generator import EXPRESSION_PRODUCTS_QUERY  # noqa: E402
from src.neo4j_connector import get_graph  # noqa: E402


def lengths(adj):
    nodes = sorted(set(adj) | {t for ts in adj.values() for t in ts})
    L, big = [], 0
    for comp in ll.components(nodes, adj):
        big = max(big, len(comp))
        L += list(ll.shortest_loops(comp, adj).values())
    return f"cyclic {len(L)}, largest {big}, longest {max(L, default=0)}, over 20: {sum(x > 20 for x in L)}, over 50: {sum(x > 50 for x in L)}"


def main():
    build = Path(sys.argv[1])
    tot = Counter()
    for pid in sys.argv[2:]:
        pdir = build / pid
        stid, kind = {}, {}
        for r in csv.DictReader(open(pdir / "nodes.csv")):
            stid[r["uuid"]], kind[r["uuid"]] = r["diagram_entity_id"], r["node_kind"]
        E = []
        for n in ("logic_network.csv", "boundary_edges.csv"):
            E += list(csv.DictReader(open(pdir / n)))
        made = defaultdict(set)
        for e in E:
            if e["edge_type"] == "output":
                made[e["target_id"]].add(stid.get(e["source_id"], ""))
        rids = sorted({stid[u] for u in kind if kind[u] == "reaction"})
        pairs = {(r["r"], r["o"]) for r in get_graph().run(EXPRESSION_PRODUCTS_QUERY, ids=rids).data()}
        is_join = lambda e: e["edge_type"] in ("assembly", "set_member") and e["source_id"] in made  # noqa: E731
        joins = [e for e in E if is_join(e)]
        base = [e for e in E if not is_join(e) and e["edge_type"] != "depletion"]
        und, fwd = defaultdict(set), defaultdict(set)
        for e in base:
            und[e["source_id"]].add(e["target_id"])
            und[e["target_id"]].add(e["source_id"])
            fwd[e["source_id"]].add(e["target_id"])
        part = {}
        for s in list(und) + [x for e in joins for x in (e["source_id"], e["target_id"])]:
            if s in part:
                continue
            part[s] = s
            todo = deque([s])
            while todo:
                for w in und.get(todo.popleft(), ()):
                    if w not in part:
                        part[w] = s
                        todo.append(w)

        def reaches(a, b):
            seen, todo = {a}, deque([a])
            while todo:
                v = todo.popleft()
                if v == b:
                    return True
                for w in fwd.get(v, ()):
                    if w not in seen:
                        seen.add(w)
                        todo.append(w)
            return False
        c, cross = Counter(), []
        for e in joins:
            s, t = e["source_id"], e["target_id"]
            expr = any((rx, stid.get(s, "").split("::")[0]) in pairs for rx in made[s])
            if part[s] != part[t]:
                k = "cross-part"
                cross.append(e)
            else:
                k = "same part, source already reached target" if reaches(s, t) else "same part, not otherwise connected downstream"
            c[(k, "expression" if expr else "other reaction")] += 1
        padj = defaultdict(set)
        for e in cross:
            padj[part[e["source_id"]]].add(part[e["target_id"]])
        pcyc = sum(len(x) for x in ll.components(sorted(set(padj) | {t for ts in padj.values() for t in ts}), padj))
        sizes = Counter(part.values())
        print(f"{pid}: parts {len(sizes)} (largest {max(sizes.values())} of {len(part)} nodes); identity joins {len(joins)}")
        for k, v in sorted(c.items()):
            print(f"    {k[0]} | made by {k[1]}: {v}")
            tot[k] += v
        print(f"    parts on a cycle of cross-part joins: {pcyc}")
        full, only_cross, none = defaultdict(set), defaultdict(set), defaultdict(set)
        for e in E:
            full[e["source_id"]].add(e["target_id"])
            if not is_join(e):
                only_cross[e["source_id"]].add(e["target_id"])
                none[e["source_id"]].add(e["target_id"])
        for e in cross:
            only_cross[e["source_id"]].add(e["target_id"])
        print("    loops as built:              ", lengths(full))
        print("    loops, cross-part joins only:", lengths(only_cross))
        print("    loops, no identity join:     ", lengths(none), flush=True)
    if len(sys.argv) > 3:
        print("TOTAL")
        for k, v in sorted(tot.items()):
            print(f"    {k[0]} | made by {k[1]}: {v}")


if __name__ == "__main__":
    main()
