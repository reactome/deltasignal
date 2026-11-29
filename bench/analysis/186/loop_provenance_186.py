#!/usr/bin/env python3
"""specs/186 amendment 4: is every loop in a generated network in Reactome?

For each pathway of a build, every edge and every join inside a cycle is checked against Neo4j.

Edges. An `input`, `catalyst`, `regulator` or `output` edge names a reaction and an entity. It is `curated` when
the database gives that reaction that entity in that role (`member`: the entity is a member of the curated set;
a regulator's sign is compared too). Any other edge type is the generator's own structure and is counted by type.

Joins. A cycle passes through an entity node by entering on one edge and leaving on another. Where it enters as
reaction A's output and leaves as reaction B's input, catalyst or regulator, the generator has made A's product
and B's participant ONE node. That is curated only if the database links the pair:
  pe     B -[:precedingEvent]-> A
  flow   the diagram draws A's output glyph as B's input or catalyst
  reg    the diagram draws A's output glyph as B's activator or inhibitor
  self   A and B are the same reaction, which the database gives the entity as output and as participant
  none   nothing links the pair: the join is the generator's
A set pass-through (variant_pool, variant_split, set_member) is followed to the reactions at its far end:
`pass_linked` if the database links any producer behind it to the consumer (or the producer to any consumer
beyond it), else `pass_none`; a pass-through that only meets structural edges is `struct`. A join with any other structural edge on either side (assembly, dissociation,
depletion, specialization, recycle ...) is `struct`.

Loops are then recomputed on the line graph (one vertex per edge, joined through a node) with joins removed:
  all        every join (the network as generated)
  linked     without `none` and `pass_none`
  curated    without `none` and `struct`: loops made only of curated edges and curated links
  pe_flow    `pe`, `self` and `flow` joins; pe_reg: `pe`, `self` and `reg` joins
  pe         only `pe` and `self` joins
and the database's own loop over the pathway's reactions (precedingEvent pairs plus drawn pairs) is reported.

Run with the generator's Python:
  LNG_DIAGRAM_DIR=<dir> LNG_DIAGRAM_SUBPATHWAYS=1 loop_provenance_186.py BUILD_DIR OUT_PREFIX [PATHWAY ...]
Writes OUT_PREFIX.tsv (per pathway) and OUT_PREFIX.none.tsv (every `none` and `pass_none` join inside a loop).
"""
import csv
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, os.environ.get("LOGIC_NETWORK_GENERATOR", str(Path.home() / "gitroot" / "logic-network-generator")))
from structure_186 import sccs  # noqa: E402
from src import diagram_connectivity as dc  # noqa: E402
from src.neo4j_connector import get_graph  # noqa: E402

CONSUME = {"input", "catalyst", "regulator"}
PASS = {"variant_pool", "variant_split", "set_member"}
ROLE_Q = {
    "input": "MATCH (r)-[:input]->(e) RETURN r.stId AS r, e.stId AS e, '' AS s",
    "output": "MATCH (r)-[:output]->(e) RETURN r.stId AS r, e.stId AS e, '' AS s",
    "catalyst": "MATCH (r)-[:catalystActivity]->(:CatalystActivity)-[:physicalEntity]->(e) "
                "RETURN r.stId AS r, e.stId AS e, '' AS s",
    "regulator": "MATCH (r)-[:regulatedBy]->(g:Regulation)-[:regulator]->(e) RETURN r.stId AS r, e.stId AS e, "
                 "CASE WHEN 'NegativeRegulation' IN labels(g) THEN 'neg' ELSE 'pos' END AS s",
}
PREFIX = "MATCH (p:Pathway {stId: $pid})-[:hasEvent*]->(r:ReactionLikeEvent) WITH DISTINCT r "
PE_Q = ("MATCH (p:Pathway {stId: $pid})-[:hasEvent*]->(f:ReactionLikeEvent)-[:precedingEvent]->(a:ReactionLikeEvent) "
        "RETURN DISTINCT a.stId AS a, f.stId AS f")
_members = None


def set_members():
    """{set stId: every stId under it through hasMember / hasCandidate}, closed."""
    global _members
    if _members is None:
        direct = defaultdict(set)
        for r in get_graph().run("MATCH (s:EntitySet)-[:hasMember|hasCandidate]->(m) "
                                 "RETURN s.stId AS s, m.stId AS m").data():
            direct[r["s"]].add(r["m"])
        _members = {}
        for s in direct:
            seen, todo = set(), [s]
            while todo:
                for m in direct.get(todo.pop(), ()):
                    if m not in seen:
                        seen.add(m)
                        todo.append(m)
            _members[s] = seen
    return _members


def database(pid):
    g = get_graph()
    roles = {}
    for role, q in ROLE_Q.items():
        d = defaultdict(dict)
        for r in g.run(PREFIX + q, pid=pid).data():
            d[r["r"]][r["e"]] = r["s"]
        roles[role] = d
    pe = {(r["a"], r["f"]) for r in g.run(PE_Q, pid=pid).data()}
    return roles, pe, dc.diagram_shared_product_pairs(pid), dc.diagram_regulator_pairs(pid)


def edge_class(role, sign, rst, est, roles):
    cur = roles[role].get(rst, {})
    hit = est if est in cur else next((p for p in cur if est in set_members().get(p, ())), None)
    if hit is None:
        return "not_in_db"
    if role == "regulator" and cur[hit] != sign:
        return "sign_differs"
    return "curated" if hit == est else "member"


def audit(pdir, pid):
    stid, kind = {}, {}
    with open(pdir / "nodes.csv") as f:
        for r in csv.DictReader(f):
            stid[r["uuid"]], kind[r["uuid"]] = r["diagram_entity_id"].strip(), r["node_kind"]
    edges = []
    for name in ("logic_network.csv", "boundary_edges.csv"):
        if (pdir / name).exists():
            with open(pdir / name) as f:
                edges += list(csv.DictReader(f))
    adj, nodes = defaultdict(list), set()
    for e in edges:
        adj[e["source_id"]].append(e["target_id"])
        nodes.update((e["source_id"], e["target_id"]))
    comp = {}
    stack_safe = sorted(nodes)
    for i, members in enumerate(components(stack_safe, adj)):
        for n in members:
            comp[n] = i
    cyc = [e for e in edges if e["source_id"] in comp and comp[e["source_id"]] == comp.get(e["target_id"])]
    res = Counter(nodes=len(nodes), cyclic_nodes=len(comp))
    if not cyc:
        return res, []
    roles, pe, flow, reg = database(pid)

    for e in cyc:
        t = e["edge_type"]
        if t in CONSUME:
            c = edge_class(t, e["pos_neg"], stid.get(e["target_id"], ""), stid.get(e["source_id"], ""), roles)
        elif t == "output":
            c = edge_class("output", "", stid.get(e["source_id"], ""), stid.get(e["target_id"], ""), roles)
        else:
            c = f"struct:{t}"
        e["_class"] = c
        res[f"edge:{c if c.startswith('struct') else t + ':' + c}"] += 1

    by_src, by_dst = defaultdict(list), defaultdict(list)
    for i, e in enumerate(cyc):
        by_src[e["source_id"]].append(i)
        by_dst[e["target_id"]].append(i)
    joins, none_rows = defaultdict(list), []
    link = pe | flow | reg

    def reach(start, index, end, role_types):
        """Reaction stIds at the far end of pass-through chains from `start` (producers backwards, consumers forwards)."""
        out, seen, todo = set(), {start}, [start]
        while todo:
            for i in index.get(todo.pop(), ()):
                e = cyc[i]
                if e["edge_type"] in role_types:
                    out.add(stid.get(e[end], ""))
                elif e["edge_type"] in PASS and e[end] not in seen:
                    seen.add(e[end])
                    todo.append(e[end])
        return out

    for n in by_dst:
        if n not in by_src:
            continue
        for i in by_dst[n]:
            for j in by_src[n]:
                a, b = cyc[i], cyc[j]
                ta, tb = a["edge_type"], b["edge_type"]
                if kind.get(n) == "reaction":
                    c = "reaction"
                elif ta == "output" and tb in CONSUME:
                    ra, rb = stid.get(a["source_id"], ""), stid.get(b["target_id"], "")
                    c = ("self" if ra == rb else "pe" if (ra, rb) in pe else "flow" if (ra, rb) in flow
                         else "reg" if (ra, rb) in reg else "none")
                    if c == "none":
                        none_rows.append({"pathway": pid, "producer": ra, "consumer": rb, "entity": stid.get(n, ""),
                                          "node_kind": kind.get(n, ""), "role": tb, "node": n})
                elif ta in PASS and tb in PASS:
                    c = "pass"
                elif ta in PASS and tb in CONSUME:
                    rb = stid.get(b["target_id"], "")
                    ups = reach(a["source_id"], by_dst, "source_id", {"output"})
                    c = "struct" if not ups else "pass_linked" if any(x == rb or (x, rb) in link for x in ups) else "pass_none"
                    if c == "pass_none":
                        none_rows.append({"pathway": pid, "producer": "|".join(sorted(ups)), "consumer": rb,
                                          "entity": stid.get(n, ""), "node_kind": kind.get(n, ""),
                                          "role": f"{ta}>{tb}", "node": n})
                elif ta == "output" and tb in PASS:
                    ra = stid.get(a["source_id"], "")
                    downs = reach(b["target_id"], by_src, "target_id", CONSUME)
                    c = ("struct" if not downs else "pass_linked" if any(ra == y or (ra, y) in link for y in downs)
                         else "pass_none")
                    if c == "pass_none":
                        none_rows.append({"pathway": pid, "producer": ra, "consumer": "|".join(sorted(downs)),
                                          "entity": stid.get(n, ""), "node_kind": kind.get(n, ""),
                                          "role": f"{ta}>{tb}", "node": n})
                else:
                    c = "struct"
                joins[c].append((i, j))
                if c != "reaction":
                    res[f"join:{c}"] += 1

    def loop(keep):
        ladj = defaultdict(list)
        for c in keep:
            for i, j in joins.get(c, ()):
                ladj[i].append(j)
        best, touched = 0, set()
        for members in components(range(len(cyc)), ladj):
            ns = {cyc[i]["source_id"] for i in members} | {cyc[i]["target_id"] for i in members}
            touched |= ns
            best = max(best, len(ns))
        rx = {stid[n] for n in touched if kind.get(n) == "reaction"}
        return len(touched), best, rx

    base = ("reaction", "self", "pass", "pass_linked")
    for name, keep in (("all", base + ("pe", "flow", "reg", "none", "pass_none", "struct")),
                       ("linked", base + ("pe", "flow", "reg", "struct")),
                       ("curated", base + ("pe", "flow", "reg")),
                       ("pe_flow", base + ("pe", "flow")),
                       ("pe_reg", base + ("pe", "reg")),
                       ("pe", base + ("pe",))):
        res[f"{name}_nodes"], res[f"{name}_largest"], rx = loop(keep)
        res[f"{name}_reactions"] = len(rx)
        if name == "curated":
            curated_rx = rx
    # the database's own loop: reactions of this pathway on a cycle of precedingEvent or drawn pairs
    own = set().union(*(set(d) for d in roles.values()))
    dadj = defaultdict(list)
    for a, b in pe | flow | reg:
        if a in own and b in own:
            dadj[a].append(b)
    db_cyc = set().union(*components(sorted(own), dadj)) if own else set()
    db_cyc |= {a for a, b in pe | flow | reg if a == b}
    res["db_loop_reactions"] = len(db_cyc)
    padj = defaultdict(list)
    for a, b in pe:
        if a in own and b in own:
            padj[a].append(b)
    res["db_pe_loop_reactions"] = len(set().union(*components(sorted(own), padj)) | {a for a, b in pe if a == b})
    res["curated_reactions_not_in_db_loop"] = len(curated_rx - db_cyc)
    return res, none_rows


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


def main():
    build, prefix, only = Path(sys.argv[1]), sys.argv[2], set(sys.argv[3:])
    assert sccs  # the same component definition as structure_186
    rows, tot, none_all = [], Counter(), []
    for pdir in sorted(p for p in build.iterdir() if (p / "logic_network.csv").exists()):
        if only and pdir.name not in only:
            continue
        r, none_rows = audit(pdir, pdir.name)
        rows.append({"pathway": pdir.name, **r})
        none_all += none_rows
        for k, v in r.items():
            tot[k] = max(tot[k], v) if k.endswith("_largest") else tot[k] + v
        print(pdir.name, {k: r[k] for k in ("cyclic_nodes", "all_largest", "linked_largest", "curated_largest",
                                             "pe_flow_largest", "pe_largest", "join:none", "join:pass_none")}, flush=True)
    cols = ["pathway"] + sorted({k for r in rows for k in r} - {"pathway"})
    with open(prefix + ".tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", restval=0)
        w.writeheader()
        w.writerows(rows)
    with open(prefix + ".none.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pathway", "producer", "consumer", "entity", "node_kind", "role", "node"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(none_all)
    print("TOTAL")
    for k in sorted(tot):
        print(f"  {k}\t{tot[k]}")


if __name__ == "__main__":
    main()
