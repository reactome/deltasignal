import csv, sys
from collections import defaultdict, deque, Counter
from pathlib import Path
sys.path.insert(0, 'bench/analysis/186')
import loop_lengths_186 as ll
build = Path(sys.argv[1])
tot = Counter()
for pid in sys.argv[2:]:
    pdir = build / pid
    kind = {r['uuid']: r['node_kind'] for r in csv.DictReader(open(pdir/'nodes.csv'))}
    E = []
    for n in ('logic_network.csv', 'boundary_edges.csv'): E += list(csv.DictReader(open(pdir/n)))
    adj = defaultdict(set)
    for e in E:
        if e['edge_type'] != 'depletion': adj[e['source_id']].add(e['target_id'])
    dep = [(e['source_id'], e['target_id']) for e in E if e['edge_type'] == 'depletion']
    def reaches(a, b):
        seen, todo = {a}, deque([a])
        while todo:
            v = todo.popleft()
            if v == b: return True
            for w in adj.get(v, ()):
                if w not in seen: seen.add(w); todo.append(w)
        return False
    up = [(s, t) for s, t in dep if reaches(t, s)]
    keep = set(up)
    def lengths(edges_dep):
        a2 = defaultdict(set)
        for k, v in adj.items(): a2[k] |= v
        for s, t in edges_dep: a2[s].add(t)
        nodes = sorted(set(a2) | {t for ts in a2.values() for t in ts})
        L = []
        for comp in ll.components(nodes, a2):
            L += list(ll.shortest_loops(comp, a2).values())
        return len(L), max(L, default=0), sum(1 for x in L if x > 20), sum(1 for x in L if x > 50)
    print(pid, 'depletion edges', len(dep), 'target feeds its depleter:', len(up), flush=True)
    for name, d in (('all depletion', dep), ('only where the target feeds the depleter', up), ('no depletion', [])):
        c, mx, o20, o50 = lengths(d)
        print(f'   {name}: cyclic {c}, longest {mx}, over 20: {o20}, over 50: {o50}', flush=True)
