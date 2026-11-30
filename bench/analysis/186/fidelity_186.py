#!/usr/bin/env python3
"""specs/186 amendment 13: is a generated network faithful to Reactome, in both directions?

Per pathway of a build, against Neo4j and the diagrams (the whole network, not only its loops):

NETWORK -> DATABASE (nothing invented)
  F1  every input / output / catalyst / regulator edge: the reaction holds that entity (or a set holding it) in
      that role, regulators with the same sign                         -> edge_curated, edge_member, edge_NOT_IN_DB
  F2  every variant node's chosen members belong to one of its source sets   -> variant_ok, variant_BAD
  F3  every join (a reaction's product read by another reaction through one node): precedingEvent, drawn flow,
      drawn regulator, the same reaction, or NONE                      -> join_pe, join_flow, join_reg, join_self, join_NONE
  F4  every generator-made edge, by type                               -> gen_<type>

DATABASE -> NETWORK (nothing lost)
  R1  every reaction of the pathway has a reaction node                -> rx_present, rx_MISSING
  R2  every curated participant of every present reaction is read or written by some copy of it, by the entity
      itself, a member of it, or a pool of it                          -> part_present, part_MISSING
  R3  every precedingEvent pair whose two reactions share an entity (the first's output is the second's input,
      catalyst or regulator) is joined through a node                  -> pe_joined, pe_UNJOINED
  R4  every drawn link is joined through a node                        -> drawn_joined, drawn_UNJOINED

Run with the generator's Python:
  LNG_DIAGRAM_DIR=<dir> LNG_DIAGRAM_SUBPATHWAYS=1 fidelity_186.py BUILD_DIR OUT_PREFIX [PATHWAY ...]
Writes OUT_PREFIX.tsv (per pathway) and OUT_PREFIX.failures.tsv (every failing item, to trace).
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import loop_provenance_186 as lp  # noqa: E402

ROLES = ("input", "output", "catalyst", "regulator")
PASS = lp.PASS


def audit(pdir, pid):
    stid, kind, chosen, sources = {}, {}, {}, {}
    with open(pdir / "nodes.csv") as f:
        for r in csv.DictReader(f):
            u = r["uuid"]
            stid[u], kind[u] = r["diagram_entity_id"].strip(), r["node_kind"]
            chosen[u] = [m for m in (r.get("chosen_members") or "").split("|") if m]
            sources[u] = [m for m in (r.get("source_sets") or "").split("|") if m]
    edges = []
    for name in ("logic_network.csv", "boundary_edges.csv"):
        if (pdir / name).exists():
            with open(pdir / name) as f:
                edges += list(csv.DictReader(f))
    roles, pe, flow, reg = lp.database(pid)
    members = lp.set_members()
    res, fails = Counter(), []

    def fail(check, a="", b="", c=""):
        fails.append({"pathway": pid, "check": check, "reaction": a, "entity": b, "detail": c})

    # reaction stId of an edge: the reaction node it touches
    def rx_of(e):
        return stid.get(e["target_id"] if e["edge_type"] != "output" else e["source_id"], "")

    def en_of(e):
        return e["source_id"] if e["edge_type"] != "output" else e["target_id"]

    # F1 and the material for R2
    held = defaultdict(set)          # (reaction stId, role) -> entity stIds some copy reads or writes (pools unfolded)
    pool_members = defaultdict(set)
    for e in edges:
        if e["edge_type"] in PASS:
            pool_members[e["target_id"]].add(e["source_id"])
    for e in edges:
        t = e["edge_type"]
        if t in ROLES:
            r, n = rx_of(e), en_of(e)
            c = lp.edge_class(t, e["pos_neg"], r, stid.get(n, ""), roles)
            if c in ("not_in_db", "sign_differs"):
                res["edge_NOT_IN_DB"] += 1
                fail("F1 " + c, r, stid.get(n, ""), t + " " + e["pos_neg"])
            else:
                res["edge_" + c] += 1
            todo, seen = [n], set()
            while todo:                               # a pool stands for its members
                x = todo.pop()
                if x in seen:
                    continue
                seen.add(x)
                held[(r, t)].add(stid.get(x, ""))
                todo += list(pool_members.get(x, ()))
        else:
            res["gen_" + t] += 1

    # F2
    for u, ch in chosen.items():
        if not ch:
            continue
        allowed = set().union(*[members.get(s, set()) | {s} for s in sources[u]]) if sources[u] else None
        if allowed is None or all(m in allowed for m in ch):
            res["variant_ok"] += 1
        else:
            res["variant_BAD"] += 1
            fail("F2 variant member not in its sets", "", stid[u], "|".join(m for m in ch if m not in allowed))

    # F3 and the material for R3, R4
    made_by, read_by = defaultdict(set), defaultdict(set)     # node -> reaction stIds
    for e in edges:
        if e["edge_type"] == "output":
            made_by[e["target_id"]].add(stid.get(e["source_id"], ""))
        elif e["edge_type"] in lp.CONSUME:
            read_by[e["source_id"]].add(stid.get(e["target_id"], ""))
    # a pass-through hands its producers on to what it feeds
    for _ in range(4):
        moved = False
        for e in edges:
            if e["edge_type"] in PASS and not made_by[e["source_id"]] <= made_by[e["target_id"]]:
                made_by[e["target_id"]] |= made_by[e["source_id"]]
                moved = True
        if not moved:
            break
    joined = set()
    for n in set(made_by) & set(read_by):
        for a in made_by[n]:
            for b in read_by[n]:
                joined.add((a, b))
    for a, b in joined:
        c = "self" if a == b else "pe" if (a, b) in pe else "flow" if (a, b) in flow else "reg" if (a, b) in reg else "NONE"
        res["join_" + c] += 1
        if c == "NONE":
            fail("F3 join with no link", a, "", b)

    # R1, R2
    present = {stid[u] for u in kind if kind[u] == "reaction"}
    all_rx = set().union(*(set(d) for d in roles.values())) if roles else set()
    for r in sorted(all_rx):
        if r not in present:
            res["rx_MISSING"] += 1
            fail("R1 reaction missing", r)
            continue
        res["rx_present"] += 1
        for role in ROLES:
            for ent in roles[role].get(r, {}):
                got = held.get((r, role), set())
                if ent in got or members.get(ent, set()) & got or any(ent in members.get(g, ()) for g in got):
                    res["part_present"] += 1
                else:
                    res["part_MISSING"] += 1
                    fail("R2 participant missing", r, ent, role)

    # R3: precedingEvent pairs that share an entity; R4: drawn links
    outs = roles["output"]
    for a, b in sorted(pe):
        if a not in present or b not in present:
            continue
        uses = set(roles["input"].get(b, {})) | set(roles["catalyst"].get(b, {})) | set(roles["regulator"].get(b, {}))
        if not set(outs.get(a, {})) & uses:
            res["pe_no_shared_entity"] += 1
        elif (a, b) in joined:
            res["pe_joined"] += 1
        else:
            res["pe_UNJOINED"] += 1
            fail("R3 precedingEvent hand-off not joined", a, "|".join(sorted(set(outs.get(a, {})) & uses)), b)
    for a, b in sorted(flow | reg):
        if a not in present or b not in present:
            continue
        if (a, b) in joined:
            res["drawn_joined"] += 1
        else:
            res["drawn_UNJOINED"] += 1
            fail("R4 drawn link not joined", a, "", b)
    return res, fails


def main():
    build, prefix, only = Path(sys.argv[1]), sys.argv[2], set(sys.argv[3:])
    rows, tot, allf = [], Counter(), []
    for pdir in sorted(p for p in build.iterdir() if (p / "logic_network.csv").exists()):
        if only and pdir.name not in only:
            continue
        r, fails = audit(pdir, pdir.name)
        rows.append({"pathway": pdir.name, **r})
        allf += fails
        tot.update(r)
        bad = {k: v for k, v in r.items() if k.isupper() or any(w in k for w in ("NOT_IN_DB", "BAD", "NONE", "MISSING", "UNJOINED"))}
        print(pdir.name, bad or "clean", flush=True)
    cols = ["pathway"] + sorted({k for r in rows for k in r} - {"pathway"})
    with open(prefix + ".tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", restval=0)
        w.writeheader()
        w.writerows(rows)
    with open(prefix + ".failures.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pathway", "check", "reaction", "entity", "detail"], delimiter="\t")
        w.writeheader()
        w.writerows(allf)
    print("TOTAL", build.name)
    for k in sorted(tot):
        print(f"  {k}\t{tot[k]}")
    print("  failures by check:", dict(Counter(f["check"] for f in allf)))


if __name__ == "__main__":
    main()
