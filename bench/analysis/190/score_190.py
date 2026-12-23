#!/usr/bin/env python3
"""specs/190: score the placed literature arms (run name lit190) against `without`, on the one held-out pathway.

Per arm (placed, placed_steady, activity_only): fixed / broken / net on korkut (a drug set's own markers excluded)
with the exact two-sided sign test, coverage gained, change calls on newly reached readouts, and the curator axes
(reported, never gated). The gate is read on `placed_steady` only. Also, per arm, the korkut rows by status (a
total-protein row whose starting copy an edge now feeds leaves scoring as `no_copy`).

Usage: score_190.py BUILDS_ROOT SHA OUT_JSON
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
from score_187 import summary  # noqa: E402
from score_189 import primary_counts, sign_p  # noqa: E402

P, RUN = "20261223-lit-035-", "lit190"
ARMS = ("placed", "placed_steady", "activity_only")
PRIMARY_ARM = "placed_steady"


def main():
    from holdout_report import TUNING_PATHWAYS
    from engagement_161 import marker_names
    import dataset_roles
    dataset_roles.require_role("korkut2015", "fit")
    builds, sha, out_json = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    marks, tuning = marker_names(), set(TUNING_PATHWAYS)

    def folder(name):
        return builds / (P + name) / "results" / sha / RUN

    def arm(name):
        d = folder(name)
        if not (d / "korkut_cases.tsv").exists():
            return None
        axes = s.load_mpb(d.parent / (RUN + "_cur") / "curator_cases.tsv", tuning, "curator")   # the --limit 1 run
        axes["korkut"] = s.load_korkut(d / "korkut_cases.tsv", marks)
        return axes

    def statuses(name):
        f = folder(name) / "korkut_cases.tsv"
        return dict(Counter(r["status"] for r in csv.DictReader(open(f), delimiter="\t"))) if f.exists() else None

    control = arm("without")
    if control is None:
        raise SystemExit("the control run is missing")
    res = {"pairs": {}, "missing": [], "korkut_status": {"without": statuses("without")}}
    for name in ARMS:
        other = arm(name)
        if other is None:
            res["missing"].append(name)
            continue
        c = s168.compare(control, other)
        f, b = primary_counts(c)
        res["pairs"][name] = {**summary(c), "primary_fixed": f, "primary_broken": b, "primary_sign_p": sign_p(f, b)}
        res["korkut_status"][name] = statuses(name)
    if PRIMARY_ARM in res["pairs"]:
        r = res["pairs"][PRIMARY_ARM]
        res["gate"] = {"arm": PRIMARY_ARM, "net": r["primary_net"], "sign_p": r["primary_sign_p"],
                       "pass": False if r["primary_net"] <= 0 else "pending shuffles" if r["primary_sign_p"] < 0.05
                       else False,
                       "shuffles": "not run: net <= 0 (registered)" if r["primary_net"] <= 0 else "to run"}
    out_json.write_text(json.dumps(res, indent=1, default=str))
    for name, r in res["pairs"].items():
        print(f"{name:>14}: primary net {r['primary_net']:+d} ({r['primary_fixed']}/{r['primary_broken']}, "
              f"sign p {r['primary_sign_p']:.2g})  " + "  ".join(
                  f"{ax} {v['net']:+d} ({v['fixed']}/{v['broken']}; new reach {v['coverage_gained']}, "
                  f"new change calls {v['new_change_calls']})" for ax, v in r.items() if isinstance(v, dict)))
    print("korkut rows by status:", res["korkut_status"])
    print("GATE:", res.get("gate"), " missing:", res["missing"])


if __name__ == "__main__":
    main()
