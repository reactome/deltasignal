#!/usr/bin/env python3
"""specs/187: for each case the literature edges lose (right without, wrong with), the literature edges on a
shortest route from the pinned nodes to the readout in the `with` network, by edge_key.

Curator and experimental case files carry the pinned and readout uuids; korkut's do not, so korkut is summarised by
drug target and readout only. Output: one row per lost case and a count of how many lost cases each edge_key is on.

Usage: lost_routes_187.py BUILDS_ROOT SHA OUT_PREFIX
"""
import csv
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path

ID = {"PIP3_activates_AKT_signaling": "R-HSA-1257604", "RAF_MAP_kinase_cascade": "R-HSA-5673001",
      "Signaling_by_EGFR": "R-HSA-177929"}


def cases(path):
    return {(r["pathway"], r["gene"], r["direction"], r["key_output"]): r
            for r in csv.DictReader(open(path), delimiter="\t") if r.get("valid") == "1"}


def network(d):
    out = defaultdict(list)
    for name in ("logic_network.csv", "boundary_edges.csv"):
        for e in csv.DictReader(open(d / name)):
            out[e["source_id"]].append(e["target_id"])
    lit = {(r["source_id"], r["target_id"]): r for r in csv.DictReader(open(d / "literature_origin.csv"))}
    return out, lit


def route(out, src, dst):
    prev = {s: None for s in src}
    q = deque(src)
    while q:
        u = q.popleft()
        if u in dst:
            path = [u]
            while prev[path[-1]] is not None:
                path.append(prev[path[-1]])
            return path[::-1]
        for w in out.get(u, ()):
            if w not in prev:
                prev[w] = u
                q.append(w)
    return None


def main(builds, sha, prefix):
    builds = Path(builds)
    base = builds / "20261217-lit-029-without/results" / sha / "lit187"
    arm = builds / "20261217-lit-029-with/results" / sha / "lit187"
    nets, rows, on = {}, [], Counter()
    for axis in ("experimental", "curator"):
        a, b = cases(base / f"{axis}_cases.tsv"), cases(arm / f"{axis}_cases.tsv")
        for k in sorted(set(a) & set(b)):
            if not (a[k]["predicted"] == a[k]["expected"] != b[k]["predicted"]):
                continue
            pid = ID[k[0]]
            if pid not in nets:
                nets[pid] = network(builds / "20261217-lit-029-with" / pid)
            out, lit = nets[pid]
            p = route(out, [u for u in b[k]["gene_uuids"].split("|") if u], set(b[k]["output_uuids"].split("|")))
            keys = [lit[(x, y)]["edge_key"] for x, y in zip(p, p[1:]) if (x, y) in lit] if p else []
            for e in set(keys):
                on[(pid, e)] += 1
            rows.append([axis, pid, k[1], k[2], k[3], a[k]["expected"], a[k]["pred_ui"], b[k]["pred_ui"],
                         "no route" if p is None else len(p) - 1, ";".join(keys)])
    with open(prefix + ".cases.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["axis", "pathway", "gene", "direction", "readout", "expected", "fold_without", "fold_with",
                    "route_edges", "literature_edge_keys_on_route"])
        w.writerows(rows)
    kind = {}
    for pid, (_, lit) in nets.items():
        for r in lit.values():
            kind[(pid, r["edge_key"])] = (r["kind"], r["class"], r["edge_type"], r["pos_neg"])
    with open(prefix + ".edges.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["pathway", "edge_key", "lost_cases_on_route", "kind", "class", "edge_type", "pos_neg"])
        for (pid, e), n in on.most_common():
            w.writerow([pid, e, n, *kind.get((pid, e), ("", "", "", ""))])
    n_route = sum(1 for r in rows if r[9])
    print(f"lost cases {len(rows)} (experimental {sum(r[0] == 'experimental' for r in rows)}, curator "
          f"{sum(r[0] == 'curator' for r in rows)}); with a literature edge on the shortest route {n_route}; "
          f"no route {sum(r[8] == 'no route' for r in rows)}; distinct edge_keys {len(on)}")
    for (pid, e), n in on.most_common(12):
        print(f"  {pid} {e} on {n} lost cases  {kind.get((pid, e))}")
    kb = Counter()
    ka = {(r["pathway_id"], r["drug_set"], r["readout"]): r for r in csv.DictReader(open(base / "korkut_cases.tsv"), delimiter="\t") if r["status"] == "scored"}
    for r in csv.DictReader(open(arm / "korkut_cases.tsv"), delimiter="\t"):
        k = (r["pathway_id"], r["drug_set"], r["readout"])
        if r["status"] == "scored" and k in ka and ka[k]["predicted"] == ka[k]["measured"] != r["predicted"]:
            kb[(r["pathway_id"], r["readout"], ka[k]["predicted"], r["predicted"])] += 1
    print("korkut lost by (pathway, readout, call without, call with):")
    for k, n in kb.most_common(14):
        print("  ", n, k)


if __name__ == "__main__":
    main(*sys.argv[1:4])
