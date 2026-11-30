import csv, sys, os
from collections import defaultdict, deque, Counter
from pathlib import Path
sys.path.insert(0, 'bench/analysis/186'); sys.path.insert(0, os.path.expanduser('~/gitroot/logic-network-generator'))
import loop_provenance_186 as lp
from src.neo4j_connector import get_graph
pdir, pid = Path(sys.argv[1]), sys.argv[2]
stid, kind = {}, {}
for r in csv.DictReader(open(pdir/'nodes.csv')): stid[r['uuid']], kind[r['uuid']] = r['diagram_entity_id'], r['node_kind']
E = []
for n in ('logic_network.csv', 'boundary_edges.csv'): E += list(csv.DictReader(open(pdir/n)))
adj = defaultdict(list); et = {}
for e in E:
    adj[e['source_id']].append(e['target_id']); et[(e['source_id'], e['target_id'])] = e['edge_type']
nodes = sorted(set(adj) | {t for ts in adj.values() for t in ts})
comp = max(lp.components(nodes, adj), key=len); inside = set(comp)
def cyc(s):
    prev, todo = {s: None}, deque([s])
    while todo:
        v = todo.popleft()
        for w in adj[v]:
            if w == s:
                path = [v]
                while prev[path[-1]] is not None: path.append(prev[path[-1]])
                return path[::-1]
            if w in inside and w not in prev: prev[w] = v; todo.append(w)
best = max((cyc(s) for s in comp[::max(1, len(comp)//400)]), key=len)
roles, pe, flow, reg = lp.database(pid)
names = {r['s']: r['n'] for r in get_graph().run("UNWIND $s AS s MATCH (e:DatabaseObject {stId:s}) RETURN s, e.displayName AS n", s=sorted({stid[u] for u in best})).data()}
print('component', len(comp), 'sampled longest shortest loop', len(best))
cl = Counter()
for i, u in enumerate(best):
    nxt = best[(i+1) % len(best)]; prv = best[i-1]
    tag = ''
    if kind[u] != 'reaction':
        a, b = et[(prv, u)], et[(u, nxt)]
        if a == 'output' and b in lp.CONSUME:
            ra, rb = stid[prv], stid[nxt]
            tag = 'self' if ra == rb else 'pe' if (ra, rb) in pe else 'flow' if (ra, rb) in flow else 'reg' if (ra, rb) in reg else 'NONE'
        else: tag = f'[{a}>{b}]'
        cl[tag] += 1
    print(f"{i:3d} {kind[u][:9]:9s} {stid[u]:14s} {tag:28s} {names.get(stid[u], '')[:70]}")
print(cl)
