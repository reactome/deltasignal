#!/usr/bin/env python3
"""specs/191: describe the placed literature arms (run name lit191) against `without` on the three tuning pathways.
No gate: these pathways were spent on these edges by specs/187 and specs/189.

Per arm (placed, placed_steady, activity_only), pooled and per pathway: fixed / broken / net on each axis, the
primary-pool net (korkut with a drug set's own markers excluded, plus experimental), coverage gained, change calls
on newly reached readouts. Also:
  BROKEN  the korkut calls an arm breaks, by pathway and readout kind (total protein or phospho site): the
          specs/189 trace found most of PIP3's loss on total-protein readouts;
  STATUS  korkut rows by status per arm (a total row whose starting copy an edge feeds leaves scoring);
  BASE    `without` against specs/189's `without` run, if its results are given: calls that differ.

Usage: score_191.py BUILDS_ROOT SHA OUT_JSON [SHA_189]
"""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2]))
sys.path.insert(0, str(HERE.parents[1]))
for d in ("161", "166", "168", "170", "187", "189"):
    sys.path.insert(0, str(HERE.parents[1] / d))
import score_166 as s  # noqa: E402
import score_168 as s168  # noqa: E402
from score_187 import PATHWAY_OF, pathway_key, restrict, summary  # noqa: E402
from score_189 import differing, primary_counts, sign_p  # noqa: E402

P, RUN = "20261223-lit-037-", "lit191"
ARMS = ("placed", "placed_steady", "activity_only")


def broken_by_kind(base, arm, kinds):
    """korkut keys right in `base` and wrong in `arm`, counted by (pathway id, readout kind)."""
    n = Counter()
    for k in set(base) & set(arm):
        if base[k][0] == base[k][1] and arm[k][0] != arm[k][1]:
            n[f"{k[0]} {kinds.get(k[2], 'unknown')}"] += 1
    return dict(sorted(n.items()))


def main():
    from holdout_report import TUNING_PATHWAYS
    from engagement_161 import marker_names
    import dataset_roles
    dataset_roles.require_role("korkut2015", "fit")
    builds, sha, out_json = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    sha189 = sys.argv[4] if len(sys.argv) > 4 else None
    marks, tuning = marker_names(), set(TUNING_PATHWAYS)
    lines = [ln for ln in open(HERE.parents[1] / "062" / "readouts.tsv") if not ln.startswith("#")]
    kinds = {r["readout"]: r["kind"] for r in csv.DictReader(lines, delimiter="\t")}

    def folder(name, sha_=sha, run=RUN):
        return builds / name / "results" / sha_ / run

    def arm(name, sha_=sha, run=RUN):
        d = folder(name, sha_, run)
        return s.load_arm(d, tuning, marks) if (d / "korkut_cases.tsv").exists() else None

    def statuses(name):
        f = folder(P + name) / "korkut_cases.tsv"
        return dict(Counter(r["status"] for r in csv.DictReader(open(f), delimiter="\t"))) if f.exists() else None

    control = arm(P + "without")
    if control is None:
        raise SystemExit("the control run is missing")
    res = {"pairs": {}, "per_pathway": {}, "broken_korkut": {}, "missing": [],
           "korkut_status": {"without": statuses("without")}}
    for name in ARMS:
        other = arm(P + name)
        if other is None:
            res["missing"].append(name)
            continue
        c = s168.compare(control, other)
        f, b = primary_counts(c)
        res["pairs"][name] = {**summary(c), "primary_fixed": f, "primary_broken": b, "primary_sign_p": sign_p(f, b)}
        res["per_pathway"][name] = {pid: summary(s168.compare(restrict(control, pid), restrict(other, pid)))
                                    for pid in PATHWAY_OF}
        res["broken_korkut"][name] = broken_by_kind(control["korkut"], other["korkut"], kinds)
        res["korkut_status"][name] = statuses(name)
    if sha189:
        old = arm("20261222-lit-033-without", sha189, "lit189")
        if old:
            res["base_vs_189"] = {ax: len(v) for ax, v in differing(old, control).items()}
            res["base_cases"] = {ax: [len(old[ax]), len(control[ax])] for ax in set(old) & set(control)}
    out_json.write_text(json.dumps(res, indent=1, default=str))
    for name, r in res["pairs"].items():
        print(f"{name:>14}: primary net {r['primary_net']:+d} ({r['primary_fixed']}/{r['primary_broken']}, "
              f"sign p {r['primary_sign_p']:.2g})  " + "  ".join(
                  f"{ax} {v['net']:+d} ({v['fixed']}/{v['broken']}; new reach {v['coverage_gained']}, "
                  f"new change calls {v['new_change_calls']})" for ax, v in r.items() if isinstance(v, dict)))
        for pid, pr in res["per_pathway"][name].items():
            print(f"                {pid}: primary net {pr['primary_net']:+d}  " + "  ".join(
                f"{ax} {v['net']:+d} ({v['fixed']}/{v['broken']})" for ax, v in pr.items() if isinstance(v, dict)))
        print("                broken korkut calls by pathway and readout kind:", res["broken_korkut"][name])
    print("korkut rows by status:", res["korkut_status"])
    print("BASE vs specs/189 `without` (calls differing):", res.get("base_vs_189"), res.get("base_cases"))
    print("missing:", res["missing"])


if __name__ == "__main__":
    main()
