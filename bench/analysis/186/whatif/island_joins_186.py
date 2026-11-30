#!/usr/bin/env python3
"""specs/186 amendment 15 (what-if, no rebuild): identity joins by whether they connect two ISLANDS of the curated
reaction graph.

An island is a weakly connected group of the pathway's reactions under precedingEvent and drawn links (flow and
regulator). (Weak components of the whole network do not work as "parts": shared starting copies make almost the
whole pathway one part.) An identity join is a boundary edge whose source is a produced copy; it joins the
reaction(s) that make the copy to the reaction(s) that read the starting complex it is assembled into.

Per pathway: islands and how many are a single reaction; joins by (between islands / inside one island) x (made by
gene expression / another reaction) x (maker's island is a single reaction or not); whether between-island joins
form a cycle of islands; loop lengths keeping only between-island joins, and only expression joins.

Run with the generator's Python (LNG_DIAGRAM_DIR, LNG_DIAGRAM_SUBPATHWAYS as the build): island_joins_186.py BUILD_DIR PATHWAY ...
"""
import csv
import os
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, os.environ.get("LOGIC_NETWORK_GENERATOR", str(Path.home() / "gitroot" / "logic-network-generator")))
import loop_lengths_186 as ll  # noqa: E402
import loop_provenance_186 as lp  # noqa: E402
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
    for pid in sys.argv[2:]:
        pdir = build / pid
        stid, kind = {}, {}
        for r in csv.DictReader(open(pdir / "nodes.csv")):
            stid[r["uuid"]], kind[r["uuid"]] = r["diagram_entity_id"], r["node_kind"]
        E = []
        for n in ("logic_network.csv", "boundary_edges.csv"):
            E += list(csv.DictReader(open(pdir / n)))
        made, reads, asm = defaultdict(set), defaultdict(set), defaultdict(set)
        for e in E:
            if e["edge_type"] == "output":
                made[e["target_id"]].add(stid.get(e["source_id"], ""))
            elif e["edge_type"] in lp.CONSUME:
                reads[e["source_id"]].add(stid.get(e["target_id"], ""))
            elif e["edge_type"] in ("assembly", "set_member", "variant_pool", "variant_split"):
                asm[e["source_id"]].add(e["target_id"])

        def readers(n, seen):
            if n in seen:
                return set()
            seen.add(n)
            out = set(reads.get(n, ()))
            for t in asm.get(n, ()):
                out |= readers(t, seen)
            return out
        rids = sorted({stid[u] for u in kind if kind[u] == "reaction"})
        roles, pe, flow, reg = lp.database(pid)
        und = defaultdict(set)
        for a, b in pe | flow | reg:
            if a in rids and b in rids:
                und[a].add(b)
                und[b].add(a)
        island = {}
        for s in rids:
            if s in island:
                continue
            island[s] = s
            todo = deque([s])
            while todo:
                for w in und.get(todo.popleft(), ()):
                    if w not in island:
                        island[w] = s
                        todo.append(w)
        size = Counter(island.values())
        pairs = {(r["r"], r["o"]) for r in get_graph().run(EXPRESSION_PRODUCTS_QUERY, ids=rids).data()}
        is_join = lambda e: e["edge_type"] in ("assembly", "set_member") and e["source_id"] in made  # noqa: E731
        c, between, expr_joins = Counter(), [], []
        iadj = defaultdict(set)
        for e in E:
            if not is_join(e):
                continue
            s, t = e["source_id"], e["target_id"]
            A, B = made[s], readers(t, set())
            ia, ib = {island.get(a) for a in A}, {island.get(b) for b in B}
            expr = any((rx, stid.get(s, "").split("::")[0]) in pairs for rx in A)
            cross = not (ia & ib)
            lone = all(size.get(i, 1) == 1 for i in ia)
            c[("between islands" if cross else "inside one island", "expression" if expr else "other reaction",
               "maker is a lone reaction" if lone else "maker is in a larger island")] += 1
            if cross:
                between.append(e)
                for x in ia:
                    for y in ib:
                        iadj[x].add(y)
            if expr:
                expr_joins.append(e)
        icyc = sum(len(x) for x in ll.components(sorted(set(iadj) | {t for ts in iadj.values() for t in ts}), iadj))
        print(f"{pid}: reactions {len(rids)}, islands {len(size)} (single-reaction {sum(v == 1 for v in size.values())}, "
              f"largest {max(size.values())}); identity joins {sum(c.values())}")
        for k, v in sorted(c.items()):
            print(f"    {' | '.join(k)}: {v}")
        print(f"    islands on a cycle of between-island joins: {icyc}")
        for name, keep in (("as built", None), ("between-island joins only", between), ("expression joins only", expr_joins),
                           ("no identity join", [])):
            adj = defaultdict(set)
            for e in E:
                if keep is None or not is_join(e):
                    adj[e["source_id"]].add(e["target_id"])
            for e in keep or ():
                adj[e["source_id"]].add(e["target_id"])
            print(f"    loops, {name}: {lengths(adj)}", flush=True)


if __name__ == "__main__":
    main()
