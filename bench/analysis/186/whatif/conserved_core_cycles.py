"""specs/186: census of material cycles round which a protein core is conserved and that no pool or carrier row
handles (the WNT TCF/LEF promoter cycle is the traced case).

For each entity node on a material cycle (input / output edges only), take the shortest such cycle through it. The
cycle has a conserved core when some non-small-molecule leaf is in every entity node on it. It is handled when any
node on it is a pool state / intermediate / carrier or a carrier-loop free form.

Usage: conserved_core_cycles.py BUILD_DIR
"""
import csv
import os
import sys
from collections import defaultdict, deque


def shortest_cycle(start, out):
    prev = {start: None}
    q = deque([start])
    while q:
        u = q.popleft()
        for v in out.get(u, ()):
            if v == start:
                path = [u]
                while prev[path[-1]] is not None:
                    path.append(prev[path[-1]])
                return path[::-1]
            if v not in prev:
                prev[v] = u
                q.append(v)
    return None


def census(d):
    leaves, kind = {}, {}
    for r in csv.DictReader(open(f"{d}/nodes.csv")):
        kind[r["uuid"]] = r["node_kind"]
        leaves[r["uuid"]] = {l for l in r["member_leaves"].split("|") if l and not l.startswith("R-ALL-")}
    out = defaultdict(set)
    for e in csv.DictReader(open(f"{d}/logic_network.csv")):
        if e["edge_type"] in ("input", "output"):
            out[e["source_id"]].add(e["target_id"])
    handled = set()
    for f, cols in (("pools.csv", ["node_uuid"]), ("pool_carriers.csv", ["carrier_uuid"]),
                    ("carrier_loops.csv", ["free_uuid"])):
        if os.path.exists(f"{d}/{f}"):
            for r in csv.DictReader(open(f"{d}/{f}")):
                handled.update(r[c] for c in cols)
    st = {r["uuid"]: r["stable_id"] for r in csv.DictReader(open(f"{d}/stid_to_uuid_mapping.csv"))}
    cycles = {}
    for u in sorted(k for k in kind if kind[k] != "reaction" and leaves.get(k)):
        c = shortest_cycle(u, out)
        if not c:
            continue
        ents = [n for n in c if kind.get(n, "reaction") != "reaction" and n in leaves]
        if len(ents) < 2:
            continue
        core = set.intersection(*(leaves[n] for n in ents))
        if not core:
            continue
        key = frozenset(st.get(n, n).split("::")[0] for n in c)
        cycles.setdefault(key, (len(c) // 2, sorted(core), any(n in handled for n in c)))
    return cycles


if __name__ == "__main__":
    build = sys.argv[1]
    tot = unh = 0
    rows = []
    for p in sorted(os.listdir(build)):
        if not p.startswith("R-HSA"):
            continue
        cyc = census(f"{build}/{p}")
        n_un = [c for c in cyc.values() if not c[2]]
        tot += len(cyc)
        unh += len(n_un)
        if n_un:
            rows.append((len(n_un), p, max(c[0] for c in n_un), sorted({l for c in n_un for l in c[1]})[:4]))
    print(f"conserved-core material cycles: {tot}; with no pool or carrier row on them: {unh}")
    for n, p, longest, core in sorted(rows, reverse=True)[:25]:
        print(f"  {p:14} unhandled {n:4}  longest {longest:2} reactions  core e.g. {core}")
