#!/usr/bin/env python3
"""specs/186 amendment 3: structural measures of a build, per pathway and in total.

- nodes, edges, cyclic nodes (in a strongly connected component of two or more) and the largest component, over
  logic_network.csv plus boundary_edges.csv;
- catalyst and regulator edges by what their source node is: a copy some reaction makes (it has an `output`
  in-edge, directly or through a pool or split), or a starting copy.

Usage: structure_186.py BUILD_DIR OUT_TSV
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

PASS_THROUGH = {"variant_pool", "variant_split", "set_member"}


def sccs(nodes, adj):
    """Tarjan, iterative: sizes of the strongly connected components with two or more nodes."""
    index, low, on, stack, sizes, n = {}, {}, set(), [], [], 0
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
                    size = 0
                    while True:
                        w = stack.pop()
                        on.discard(w)
                        size += 1
                        if w == v:
                            break
                    if size > 1:
                        sizes.append(size)
    return sizes


def measure(pdir):
    edges = []
    for name in ("logic_network.csv", "boundary_edges.csv"):
        if (pdir / name).exists():
            with open(pdir / name) as f:
                edges += list(csv.DictReader(f))
    adj, inc, nodes = defaultdict(list), defaultdict(list), set()
    for e in edges:
        adj[e["source_id"]].append(e["target_id"])
        inc[e["target_id"]].append((e["source_id"], e["edge_type"]))
        nodes.update((e["source_id"], e["target_id"]))

    def made(u, seen=None):
        seen = seen or set()
        if u in seen:
            return False
        seen.add(u)
        return any(t == "output" or (t in PASS_THROUGH and made(s, seen)) for s, t in inc.get(u, ()))

    sizes = sccs(sorted(nodes), adj)
    r = Counter(nodes=len(nodes), edges=len(edges), cyclic=sum(sizes), largest=max(sizes, default=0))
    for e in edges:
        if e["edge_type"] in ("catalyst", "regulator"):
            r[f"{e['edge_type']}_{'made' if made(e['source_id']) else 'start'}"] += 1
    return r


def main():
    build, out = Path(sys.argv[1]), sys.argv[2]
    cols = ["nodes", "edges", "cyclic", "largest", "catalyst_made", "catalyst_start", "regulator_made", "regulator_start"]
    tot, rows = Counter(), []
    for pdir in sorted(p for p in build.iterdir() if (p / "logic_network.csv").exists()):
        r = measure(pdir)
        rows.append({"pathway": pdir.name, **{c: r[c] for c in cols}})
        for c in cols:
            tot[c] = max(tot[c], r[c]) if c == "largest" else tot[c] + r[c]
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pathway"] + cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(build.name, {c: tot[c] for c in cols})


if __name__ == "__main__":
    main()
