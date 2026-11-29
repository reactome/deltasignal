#!/usr/bin/env python3
"""specs/186 stage 1b: which curator and experimental cases run through the variant cap, and how they score.

Cap elements, read from the build alone: a pool node (`<stId>::pool`) and every copy of a reaction that reads one
(a reaction past LNG_MAX_VARIANTS, or one with a specs/102 summation regulator, which is also read as a pool).
A case's pins are the gene's nodes with no in-edge other than depletion (all of its nodes when there is none).

  route, cap-dependent   pins reach the readout, and not once cap elements are removed
  route, cap on a route  pins reach the readout without them, but a cap element lies between pins and readout
  route, cap-free
  no route, cap both sides   no route, yet a cap element is downstream of the pins and another upstream of the readout
  no route, other

Usage: cap_cases_186.py BUILD CASES_TSV OUT_TSV [CAPS_JSON]  (CAPS_JSON: only reactions over the cap count)
"""
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from holdout_report import TUNING_PATHWAYS  # noqa: E402

CLASSES = ("route, cap-dependent", "route, cap on a route", "route, cap-free", "no route, cap both sides",
           "no route, other")


def load(pdir, capped=None):
    """`capped`: the reaction stIds over the cap (uncap_186.py); None counts every reaction that reads a pool."""
    sid = {r["uuid"]: r["stable_id"] for r in csv.DictReader(open(pdir / "stid_to_uuid_mapping.csv"))}
    rx = {r["uuid"]: r["diagram_entity_id"] for r in csv.DictReader(open(pdir / "nodes.csv")) if r["node_kind"] == "reaction"}
    fwd, back, strong_in = defaultdict(set), defaultdict(set), set()
    pools = {u for u, s in sid.items() if s.endswith("::pool")}
    cap = set(pools) if capped is None else set()
    for f in ("logic_network.csv", "boundary_edges.csv"):
        if not (pdir / f).exists():
            continue
        for e in csv.DictReader(open(pdir / f)):
            s, t = e["source_id"], e["target_id"]
            fwd[s].add(t)
            back[t].add(s)
            if e["edge_type"] != "depletion":
                strong_in.add(t)
            if s in pools and t in rx and (capped is None or rx[t] in capped):
                cap.update((s, t))
    return fwd, back, strong_in, cap


def reach(adj, start, skip=frozenset()):
    seen, todo = set(start) - skip, [u for u in start if u not in skip]
    while todo:
        u = todo.pop()
        for v in adj.get(u, ()):
            if v not in seen and v not in skip:
                seen.add(v)
                todo.append(v)
    return seen


def main():
    build, cases_file, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
    capped = {r["reaction"] for r in json.load(open(sys.argv[4]))} if len(sys.argv) > 4 else None
    ids = {r["pathway_name"]: r["id"] for r in csv.DictReader(open(build / "pathways.tsv"), delimiter="\t")}
    cases = [r for r in csv.DictReader(open(cases_file), delimiter="\t") if r["valid"] == "1"]
    nets, fcache, bcache, rows = {}, {}, {}, []
    for r in cases:
        pw = r["pathway"]
        if pw not in nets:
            nets[pw] = load(build / ids[pw], capped)
        fwd, back, strong_in, cap = nets[pw]
        genes = [u for u in r["gene_uuids"].split("|") if u]
        pins = frozenset(u for u in genes if u not in strong_in) or frozenset(genes)
        outs = frozenset(u for u in r["output_uuids"].split("|") if u)
        kf, kb = (pw, pins), (pw, outs)
        if kf not in fcache:
            fcache[kf] = (reach(fwd, pins), reach(fwd, pins, cap))
        if kb not in bcache:
            bcache[kb] = reach(back, outs)
        f_all, f_nocap = fcache[kf]
        b_all = bcache[kb]
        if f_all & outs:
            cls = CLASSES[0] if not (f_nocap & outs) else CLASSES[1] if (f_all & b_all & cap) else CLASSES[2]
        else:
            cls = CLASSES[3] if (f_all & cap) and (b_all & cap) else CLASSES[4]
        rows.append({"pathway": pw, "gene": r["gene"], "direction": r["direction"], "key_output": r["key_output"],
                     "split": "tuning" if pw in TUNING_PATHWAYS else "held-out", "class": cls,
                     "predicted": r["predicted"], "expected": r["expected"], "category": r["category"],
                     "right": int(r["predicted"] == r["expected"]), "pathway_has_cap": int(bool(cap))})
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} valid cases; pathways with a cap element: {sum(bool(n[3]) for n in nets.values())} of {len(nets)}")
    for split in ("tuning", "held-out"):
        sub = [r for r in rows if r["split"] == split]
        if not sub:
            continue
        print(f"\n{split}: {len(sub)} cases, {sum(r['right'] for r in sub) / len(sub):.4f} right")
        for cls in CLASSES:
            c = [r for r in sub if r["class"] == cls]
            if c:
                exp = Counter("change" if r["expected"] != "1" else "no change" for r in c)
                print(f"  {cls:26} {len(c):6}  right {sum(r['right'] for r in c) / len(c):.3f}  wrong {sum(1 - r['right'] for r in c):5}"
                      f"  (expected change {exp['change']}, no change {exp['no change']})")
        inside = [r for r in sub if r["pathway_has_cap"]]
        if inside:
            print(f"  in pathways with a cap element: {len(inside)} cases, {sum(r['right'] for r in inside) / len(inside):.4f} right; "
                  f"elsewhere {sum(r['right'] for r in sub if not r['pathway_has_cap']) / max(1, len(sub) - len(inside)):.4f}")


if __name__ == "__main__":
    main()
