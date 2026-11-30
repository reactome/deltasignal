#!/usr/bin/env python3
"""specs/186 amendment 7: how LONG are the loops, as opposed to how many nodes are tangled together.

`structure_186.py` reports a strongly connected component: every node that can reach every other and back. Many
short loops sharing nodes are one large component, so its size is not a loop length. Per pathway this reports:

- each cyclic node's SHORTEST loop (a breadth-first search back to itself inside its component), counted in nodes
  (entities and reactions both count: A -> reaction -> B -> reaction -> A is 4);
- the same on the network folded to Reactome ids (every copy of a reaction or entity is one node), which removes
  the inflation from variant copies;
- per component: nodes, distinct Reactome reactions and entities, and the longest shortest-loop in it (no node of
  the component needs a longer loop than that to return to itself).

Usage: [DROP_EDGE_TYPES=depletion,assembly] loop_lengths_186.py BUILD_DIR OUT_TSV [PATHWAY ...]
(DROP_EDGE_TYPES is a what-if: the loops that remain without those edge types; nothing is rebuilt.)
"""
import csv
import os
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path

DROP = {t for t in os.environ.get("DROP_EDGE_TYPES", "").split(",") if t}   # what-if: leave these edge types out
BINS = ((2, 4), (5, 8), (9, 20), (21, 50), (51, 10 ** 9))


def components(nodes, adj):
    """Member lists of the strongly connected components with two or more nodes (iterative Tarjan)."""
    index, low, on, stack, out, n = {}, {}, set(), [], [], 0
    for root in nodes:
        if root in index:
            continue
        work = [(root, iter(adj.get(root, ())))]
        index[root] = low[root] = n
        n += 1
        stack.append(root)
        on.add(root)
        while work:
            v, it = work[-1]
            for w in it:
                if w not in index:
                    index[w] = low[w] = n
                    n += 1
                    stack.append(w)
                    on.add(w)
                    work.append((w, iter(adj.get(w, ()))))
                    break
                if w in on:
                    low[v] = min(low[v], index[w])
            else:
                work.pop()
                if work:
                    low[work[-1][0]] = min(low[work[-1][0]], low[v])
                if low[v] == index[v]:
                    members = []
                    while True:
                        w = stack.pop()
                        on.discard(w)
                        members.append(w)
                        if w == v:
                            break
                    if len(members) > 1:
                        out.append(members)
    return out


def shortest_loops(members, adj):
    """{node: length of the shortest directed cycle through it}, searching only inside the component."""
    inside = set(members)
    out = {}
    for s in members:
        dist, todo, found = {s: 0}, deque([s]), None
        while todo and found is None:
            v = todo.popleft()
            for w in adj.get(v, ()):
                if w == s:
                    found = dist[v] + 1
                    break
                if w in inside and w not in dist:
                    dist[w] = dist[v] + 1
                    todo.append(w)
        out[s] = found
    return out


def bins(lengths):
    c = Counter()
    for n in lengths:
        for lo, hi in BINS:
            if lo <= n <= hi:
                c[f"{lo}-{hi}" if hi < 10 ** 9 else f"{lo}+"] += 1
    return c


def measure(pdir):
    stid, kind = {}, {}
    with open(pdir / "nodes.csv") as f:
        for r in csv.DictReader(f):
            stid[r["uuid"]], kind[r["uuid"]] = r["diagram_entity_id"].strip() or r["uuid"], r["node_kind"]
    adj, nodes = defaultdict(set), set()
    for name in ("logic_network.csv", "boundary_edges.csv"):
        if (pdir / name).exists():
            with open(pdir / name) as f:
                for e in csv.DictReader(f):
                    if e["edge_type"] in DROP:
                        continue
                    adj[e["source_id"]].add(e["target_id"])
                    nodes.update((e["source_id"], e["target_id"]))
    res, comps = Counter(), []
    lengths = []
    for members in components(sorted(nodes), adj):
        sl = shortest_loops(members, adj)
        lengths += list(sl.values())
        comps.append({"nodes": len(members),
                      "reactions": len({stid.get(n, n) for n in members if kind.get(n) == "reaction"}),
                      "entities": len({stid.get(n, n) for n in members if kind.get(n) != "reaction"}),
                      "longest_shortest": max(sl.values()), "median_shortest": sorted(sl.values())[len(sl) // 2]})
    # folded to Reactome ids: a reaction node keeps its stId, an entity node its stId (a pool keeps its own)
    key = {n: (("rx:" if kind.get(n) == "reaction" else "pool:" if "pool" in (kind.get(n) or "") else "en:")
               + stid.get(n, n)) for n in nodes}
    fadj = defaultdict(set)
    for s, ts in adj.items():
        for t in ts:
            if key[s] != key[t]:
                fadj[key[s]].add(key[t])
    flengths, fcomps = [], []
    for members in components(sorted(set(key.values())), fadj):
        sl = shortest_loops(members, fadj)
        flengths += list(sl.values())
        fcomps.append((len(members), max(sl.values())))
    res.update(cyclic=len(lengths), components=len(comps), largest=max((c["nodes"] for c in comps), default=0),
               longest_shortest=max(lengths, default=0),
               folded_cyclic=len(flengths), folded_largest=max((n for n, _ in fcomps), default=0),
               folded_longest_shortest=max(flengths, default=0))
    for k, v in bins(lengths).items():
        res[f"len_{k}"] = v
    for k, v in bins(flengths).items():
        res[f"folded_len_{k}"] = v
    return res, comps


def main():
    build, out, only = Path(sys.argv[1]), sys.argv[2], set(sys.argv[3:])
    rows, tot, big = [], Counter(), []
    for pdir in sorted(p for p in build.iterdir() if (p / "logic_network.csv").exists()):
        if only and pdir.name not in only:
            continue
        r, comps = measure(pdir)
        rows.append({"pathway": pdir.name, **r})
        for c in comps:
            big.append((c["nodes"], pdir.name, c))
        for k, v in r.items():
            tot[k] = max(tot[k], v) if k in ("largest", "longest_shortest", "folded_largest",
                                             "folded_longest_shortest") else tot[k] + v
        print(pdir.name, dict(r), flush=True)
    cols = ["pathway"] + sorted({k for r in rows for k in r} - {"pathway"})
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", restval=0)
        w.writeheader()
        w.writerows(rows)
    print("TOTAL", build.name)
    for k in sorted(tot):
        print(f"  {k}\t{tot[k]}")
    print("largest components (nodes, pathway, reactions, entities, longest shortest loop, median):")
    for n, p, c in sorted(big, key=lambda x: -x[0])[:15]:
        print(f"  {n}\t{p}\t{c['reactions']}\t{c['entities']}\t{c['longest_shortest']}\t{c['median_shortest']}")


if __name__ == "__main__":
    main()
