#!/usr/bin/env python3
"""specs/186 amendment 10: what makes each LONG loop.

For every cyclic node whose shortest loop is longer than MIN_LEN (default 20) the shortest loop through it is
walked, and each place it passes through an entity node is classified as in `loop_provenance_186.py`:

  pe / flow / reg / self      the two reactions are linked in Neo4j or on a diagram (curated)
  none                        one reaction's product is another's participant with no link (a transitive merge)
  pool_unlinked               the same through a set pass-through (variant_pool, variant_split, set_member); a
                              pass-through between two LINKED reactions is curated and is not a cause
  <type>                      the loop uses a generator-made edge there: depletion, assembly, dissociation,
                              specialization, recycle ...
  supplement                  a regulator edge Neo4j does not hold (the specs/102 summation regulations)

A loop is CURATED if every join is pe, flow, reg or self and every reaction edge is in Neo4j. Per pathway the
script counts long-loop nodes by the set of non-curated causes on their loop, and lists the distinct long curated
loops by their Reactome reactions, so each can be looked at.

Run with the generator's Python:
  LNG_DIAGRAM_DIR=<dir> LNG_DIAGRAM_SUBPATHWAYS=1 [MIN_LEN=20] loop_causes_186.py BUILD_DIR OUT_PREFIX [PATHWAY ...]
Writes OUT_PREFIX.tsv (per pathway and cause set) and OUT_PREFIX.curated.tsv (long loops with no generator cause).
"""
import csv
import os
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import loop_provenance_186 as lp  # noqa: E402

MIN_LEN = int(os.environ.get("MIN_LEN", "20"))


def shortest_cycle(s, adj, inside):
    prev, todo = {s: None}, deque([s])
    while todo:
        v = todo.popleft()
        for w in adj.get(v, ()):
            if w == s:
                path = [v]
                while prev[path[-1]] is not None:
                    path.append(prev[path[-1]])
                return path[::-1]
            if w in inside and w not in prev:
                prev[w] = v
                todo.append(w)
    return None


def measure(pdir, pid):
    stid, kind = {}, {}
    with open(pdir / "nodes.csv") as f:
        for r in csv.DictReader(f):
            stid[r["uuid"]], kind[r["uuid"]] = r["diagram_entity_id"].strip(), r["node_kind"]
    adj, etype, sign, nodes = defaultdict(list), {}, {}, set()
    for name in ("logic_network.csv", "boundary_edges.csv"):
        if (pdir / name).exists():
            with open(pdir / name) as f:
                for e in csv.DictReader(f):
                    adj[e["source_id"]].append(e["target_id"])
                    etype[(e["source_id"], e["target_id"])] = e["edge_type"]
                    sign[(e["source_id"], e["target_id"])] = e["pos_neg"]
                    nodes.update((e["source_id"], e["target_id"]))
    comps = lp.components(sorted(nodes), adj)
    if not comps:
        return Counter(), []
    roles = pe = flow = reg = None
    by_cause, curated, seen_curated = Counter(), [], set()
    for members in comps:
        inside = set(members)
        for s in members:
            loop = shortest_cycle(s, adj, inside)
            if loop is None or len(loop) <= MIN_LEN:
                by_cause[("short",)] += 1
                continue
            if roles is None:
                roles, pe, flow, reg = lp.database(pid)
            causes = set()
            # rotate the loop to start at a reaction, then take each run of entity nodes between two reactions
            start = next((i for i, u in enumerate(loop) if kind.get(u) == "reaction"), None)
            if start is None:
                causes.add("no_reaction")
            else:
                seq = loop[start:] + loop[:start] + [loop[start]]
                i = 0
                while i < len(seq) - 1:
                    j = i + 1
                    while kind.get(seq[j]) != "reaction":
                        j += 1
                    ra, rb = stid.get(seq[i], ""), stid.get(seq[j], "")
                    types = [etype[(seq[k], seq[k + 1])] for k in range(i, j)]
                    inner = types[1:-1]                        # entity -> entity edges of the run
                    role = types[-1]
                    for t in inner:
                        if t not in lp.PASS:
                            causes.add(t)                      # depletion, assembly, specialization, recycle ...
                    if types[0] != "output" or role not in lp.CONSUME:
                        causes.add("odd_run")
                    else:
                        if lp.edge_class(role, sign[(seq[j - 1], seq[j])], rb, stid.get(seq[j - 1], ""), roles) in (
                                "not_in_db", "sign_differs") and not inner:
                            causes.add("supplement")
                        if all(t in lp.PASS for t in inner):
                            linked = ra == rb or (ra, rb) in pe or (ra, rb) in flow or (ra, rb) in reg
                            if not linked:
                                causes.add("pool_unlinked" if inner else "none")
                    i = j
            key = tuple(sorted(causes)) or ("CURATED",)
            by_cause[key] += 1
            if not causes:
                rx = tuple(sorted({stid[u] for u in loop if kind.get(u) == "reaction"}))
                if rx not in seen_curated:
                    seen_curated.add(rx)
                    curated.append({"pathway": pid, "length": len(loop), "reactions": len(rx),
                                    "reaction_ids": "|".join(rx)})
    return by_cause, curated


def main():
    build, prefix, only = Path(sys.argv[1]), sys.argv[2], set(sys.argv[3:])
    rows, cur, tot, single = [], [], Counter(), Counter()
    for pdir in sorted(p for p in build.iterdir() if (p / "logic_network.csv").exists()):
        if only and pdir.name not in only:
            continue
        by_cause, curated = measure(pdir, pdir.name)
        cur += curated
        long_n = sum(v for k, v in by_cause.items() if k != ("short",))
        if long_n:
            print(pdir.name, "long-loop nodes", long_n,
                  {"+".join(k): v for k, v in by_cause.most_common() if k != ("short",)}, flush=True)
        for k, v in by_cause.items():
            rows.append({"pathway": pdir.name, "causes": "+".join(k), "nodes": v})
            tot[k] += v
            if k != ("short",):
                for c in k:
                    single[c] += v
    with open(prefix + ".tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pathway", "causes", "nodes"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    with open(prefix + ".curated.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pathway", "length", "reactions", "reaction_ids"], delimiter="\t")
        w.writeheader()
        w.writerows(cur)
    long_n = sum(v for k, v in tot.items() if k != ("short",))
    print(f"TOTAL {build.name}: cyclic nodes {sum(tot.values())}, on a loop over {MIN_LEN}: {long_n}")
    print("  by cause set:")
    for k, v in tot.most_common():
        if k != ("short",):
            print(f"    {'+'.join(k)}\t{v}")
    print("  nodes whose long loop uses each cause (a loop can use several):")
    for c, v in single.most_common():
        print(f"    {c}\t{v}")
    print(f"  distinct long CURATED loops: {len(cur)}")


if __name__ == "__main__":
    main()
