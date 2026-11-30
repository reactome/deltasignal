import csv, sys, os
from collections import defaultdict, Counter
from pathlib import Path
sys.path.insert(0, 'bench/analysis/186'); sys.path.insert(0, os.path.expanduser('~/gitroot/logic-network-generator'))
import loop_lengths_186 as ll
from src.neo4j_connector import get_graph
build = Path(sys.argv[1])
GEN = {"assembly", "depletion", "variant_pool", "variant_split", "specialization", "recycle", "set_member", "dissociation", "released_twin"}
for pid in sys.argv[2:]:
    pdir = build / pid
    parents = defaultdict(set)
    for r in get_graph().run("MATCH (p:Pathway {stId:$p})-[:hasEvent*0..]->(sp:Pathway)-[:hasEvent]->(r:ReactionLikeEvent) RETURN r.stId AS r, collect(DISTINCT sp.stId) AS sp", p=pid).data():
        parents[r['r']] = set(r['sp'])
    # SCOPE_UP=k widens the scope k levels: a leaf pathway also counts as its parent pathways (never the build's own pathway)
    up = {r['c']: set(r['ps']) - {pid} for r in get_graph().run("MATCH (p:Pathway {stId:$p})-[:hasEvent*0..]->(a:Pathway)-[:hasEvent]->(c:Pathway) RETURN c.stId AS c, collect(DISTINCT a.stId) AS ps", p=pid).data()}
    for _ in range(int(os.environ.get('SCOPE_UP', '0'))):
        for r in parents:
            parents[r] = parents[r] | set().union(*[up.get(x, set()) for x in parents[r]])
    stid, kind = {}, {}
    for r in csv.DictReader(open(pdir/'nodes.csv')): stid[r['uuid']], kind[r['uuid']] = r['diagram_entity_id'], r['node_kind']
    E = []
    for n in ('logic_network.csv', 'boundary_edges.csv'): E += list(csv.DictReader(open(pdir/n)))
    nb = defaultdict(set)
    for e in E: nb[e['source_id']].add(e['target_id']); nb[e['target_id']].add(e['source_id'])
    ctx = {}
    for u in nb:
        if kind.get(u) == 'reaction': ctx[u] = parents.get(stid[u], set())
    for u in nb:
        if u not in ctx:
            ctx[u] = set().union(*[ctx[v] for v in nb[u] if kind.get(v) == 'reaction']) if any(kind.get(v) == 'reaction' for v in nb[u]) else None
    for u in nb:
        if ctx[u] is None:
            c = [ctx[v] for v in nb[u] if ctx.get(v)]
            ctx[u] = set().union(*c) if c else set()
    def lengths(keep):
        adj = defaultdict(set)
        for e in E:
            if keep(e): adj[e['source_id']].add(e['target_id'])
        nodes = sorted(set(adj) | {t for ts in adj.values() for t in ts})
        L, big = [], 0
        for comp in ll.components(nodes, adj):
            big = max(big, len(comp)); L += list(ll.shortest_loops(comp, adj).values())
        return f"cyclic {len(L)}, largest {big}, longest {max(L, default=0)}, over 20: {sum(x > 20 for x in L)}, over 50: {sum(x > 50 for x in L)}"
    cross = lambda e: e['edge_type'] in GEN and not (ctx[e['source_id']] & ctx[e['target_id']])
    c = Counter((e['edge_type'], cross(e)) for e in E if e['edge_type'] in GEN)
    print(pid, 'leaf pathways', len(set().union(*parents.values())), flush=True)
    print('   generator-made edges, same leaf pathway / across leaf pathways:', {t: (c[(t, False)], c[(t, True)]) for t in sorted({k[0] for k in c})})
    print('   as built:                         ', lengths(lambda e: True), flush=True)
    print('   without cross-leaf generator edges:', lengths(lambda e: not cross(e)), flush=True)
    print('   without any generator edge:        ', lengths(lambda e: e['edge_type'] not in GEN), flush=True)
