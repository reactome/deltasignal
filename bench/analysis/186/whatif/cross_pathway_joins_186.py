import csv, sys, os, json
from collections import defaultdict, Counter
from pathlib import Path
sys.path.insert(0, 'bench/analysis/186'); sys.path.insert(0, os.path.expanduser('~/gitroot/logic-network-generator'))
import loop_provenance_186 as lp
from src.neo4j_connector import get_graph
from src import diagram_connectivity as dc
pdir, pid = Path(sys.argv[1]), sys.argv[2]
g = get_graph()
stid, kind = {}, {}
for r in csv.DictReader(open(pdir/'nodes.csv')): stid[r['uuid']], kind[r['uuid']] = r['diagram_entity_id'], r['node_kind']
L = list(csv.DictReader(open(pdir/'logic_network.csv'))); B = list(csv.DictReader(open(pdir/'boundary_edges.csv')))
made = defaultdict(set); reads = defaultdict(set)
for e in L:
    if e['edge_type'] == 'output': made[e['target_id']].add(stid[e['source_id']])
    elif e['edge_type'] in lp.CONSUME: reads[e['source_id']].add(stid[e['target_id']])
asm_out = defaultdict(set)
for e in B:
    if e['edge_type'] in ('assembly', 'set_member'): asm_out[e['source_id']].add(e['target_id'])
def consumers(n, seen=None):          # reactions reading n or a complex n is assembled into
    seen = seen or set()
    if n in seen: return set()
    seen.add(n); out = set(reads.get(n, ()))
    for t in asm_out.get(n, ()): out |= consumers(t, seen)
    return out
leaf = {r['r']: set(r['sp']) for r in g.run("MATCH (p:Pathway {stId:$p})-[:hasEvent*0..]->(sp:Pathway)-[:hasEvent]->(r:ReactionLikeEvent) RETURN r.stId AS r, collect(DISTINCT sp.stId) AS sp", p=pid).data()}
roles, pe, flow, reg = lp.database(pid)
# which reactions each diagram draws, and the glyphs of each
ddir = dc._diagram_dir(); drawn_on = defaultdict(set)
for d in dict.fromkeys([dc._covering_diagram_stid(pid)] + dc._subpathway_diagram_stids(pid)):
    gr = json.loads((ddir/f'{d}.graph.json').read_text()); lay = json.loads((ddir/f'{d}.json').read_text())
    onlay = {e.get('reactomeId') for e in lay.get('edges', [])}
    for e in gr.get('edges', []):
        if e.get('stId') and e['dbId'] in onlay: drawn_on[e['stId']].add(d)
rows = []
for e in B:
    if e['edge_type'] != 'assembly' or not made.get(e['source_id']): continue
    A = made[e['source_id']]; Bs = consumers(e['target_id'])
    for a in A:
        for b in Bs:
            if a == b or (leaf.get(a, set()) & leaf.get(b, set())): continue
            rows.append((stid[e['source_id']], a, b))
rows = sorted(set(rows))
names = {r['s']: r['n'] for r in g.run("UNWIND $s AS s MATCH (e:DatabaseObject {stId:s}) RETURN s, e.displayName AS n", s=sorted({x for r in rows for x in r} | {x for v in leaf.values() for x in v})).data()}
c = Counter()
print('cross-sub-pathway joins of a produced component into a starting complex:', len(rows))
for ent, a, b in rows:
    link = 'precedingEvent' if (a, b) in pe else 'drawn' if ((a, b) in flow or (a, b) in reg) else 'none'
    same = bool(drawn_on[a] & drawn_on[b])
    c[(link, 'same diagram' if same else 'different diagrams')] += 1
print(c)
seen = set()
for ent, a, b in rows:
    if (ent, a) in seen: continue
    seen.add((ent, a))
    link = 'precedingEvent' if (a, b) in pe else 'drawn' if ((a, b) in flow or (a, b) in reg) else 'none'
    if len(seen) <= 14:
        print(f"- {names.get(ent, ent)[:38]} | made by: {names.get(a, a)[:48]} [{', '.join(names.get(x, x)[:28] for x in sorted(leaf.get(a, ())))}]\n     used (inside a complex) by: {names.get(b, b)[:52]} [{', '.join(names.get(x, x)[:28] for x in sorted(leaf.get(b, ())))}] | link: {link}; diagrams {sorted(drawn_on[a])} / {sorted(drawn_on[b])}")
