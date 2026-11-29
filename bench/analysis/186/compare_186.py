#!/usr/bin/env python3
"""specs/186: paired comparison of an arm against a control, case by case.

Curator / experimental case files are keyed by (pathway, gene, direction, key_output); a korkut file by
(pathway_id, drug_set, readout). A case counts where it is valid/scored in BOTH. Reports accuracy, fixed and broken
with an exact two-sided sign test, the split into tuning and held-out pathways (curator files), the same with RAF
set aside, converged solves, and the pathways that move.

Usage: compare_186.py CONTROL_CASES ARM_CASES [TOP_N_PATHWAYS]
"""
import csv
import sys
from collections import Counter
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from holdout_report import TUNING_PATHWAYS  # noqa: E402

RAF = {"RAF_MAP_kinase_cascade", "R-HSA-5673001"}


def load(path):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    out = {}
    for r in rows:
        if "drug_set" in r:
            if r["status"] != "scored" or r["measured"] == "":
                continue
            out[(r["pathway_id"], r["drug_set"], r["readout"])] = (r["predicted"] == r["measured"], r["converged"] == "1",
                                                                   r["pathway_id"], r["predicted"], r["measured"])
        else:
            if r["valid"] != "1":
                continue
            out[(r["pathway"], r["gene"], r["direction"], r["key_output"])] = (
                r["predicted"] == r["expected"], r["converged"] == "1", r["pathway"], r["predicted"], r["expected"])
    return out, len(rows)


def sign_p(a, b):
    n, k = a + b, min(a, b)
    return min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n) if n else 1.0


def line(label, keys, c, a):
    if not keys:
        return
    cc, ac = sum(c[k][0] for k in keys), sum(a[k][0] for k in keys)
    fx, br = sum(a[k][0] and not c[k][0] for k in keys), sum(c[k][0] and not a[k][0] for k in keys)
    moved = sum(c[k][3] != a[k][3] for k in keys)
    print(f"{label}: n {len(keys)}; control {cc} ({cc / len(keys):.4f}), arm {ac} ({ac / len(keys):.4f}); "
          f"fixed {fx}, broken {br}, net {fx - br:+d}, p {sign_p(fx, br):.3g}; calls changed {moved}; "
          f"converged {sum(c[k][1] for k in keys)} -> {sum(a[k][1] for k in keys)}")


def main():
    (c, nc), (a, na) = load(sys.argv[1]), load(sys.argv[2])
    top = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    keys = sorted(set(c) & set(a))
    print(f"rows {nc} / {na}; scored control {len(c)}, arm {len(a)}, both {len(keys)}; "
          f"only control {len(set(c) - set(a))}, only arm {len(set(a) - set(c))}")
    line("ALL", keys, c, a)
    line("ALL without RAF", [k for k in keys if c[k][2] not in RAF], c, a)
    if len(keys[0]) == 4:
        for name, test in (("TUNING", lambda p: p in TUNING_PATHWAYS), ("HELD-OUT", lambda p: p not in TUNING_PATHWAYS)):
            ks = [k for k in keys if test(c[k][2])]
            line(name, ks, c, a)
            line(f"{name} without RAF", [k for k in ks if c[k][2] not in RAF], c, a)
    by = Counter()
    for k in keys:
        if a[k][0] != c[k][0]:
            by[(c[k][2], "fixed" if a[k][0] else "broken")] += 1
    paths = sorted({p for p, _ in by}, key=lambda p: -(by[(p, "fixed")] + by[(p, "broken")]))
    print(f"pathways moved: {len(paths)} of {len({c[k][2] for k in keys})}")
    for p in paths[:top]:
        print(f"  {p}: fixed {by[(p, 'fixed')]}, broken {by[(p, 'broken')]}")


if __name__ == "__main__":
    main()
