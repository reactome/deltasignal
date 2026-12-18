#!/usr/bin/env python3
"""specs/187: score the literature source's checked-edge delivery (run name lit187).

  PARITY   `without` (the delivery with its literature rows removed) against `ours3` (the same three pathways from
           our served Release 98 build): per pathway, which classes differ. Reported, not a gate.
  NOISE    `without` under lit187 against `without` under lit187b: classes that differ between two runs.
  GATE     `with` vs `without`: the specs/168 gate (primary net > 0 and above every finished shuffle).
  KINDS    `direct` vs `without`, `indirect` vs `without`: described.
Per pair and per pathway: fixed / broken / net, coverage gained, change calls and their precision on newly reached
readouts; the curator axes are reported and never gated.

Usage: score_187.py BUILDS_ROOT SHA OUT_JSON
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2]))
sys.path.insert(0, str(HERE.parents[1]))
for d in ("161", "166", "168", "170"):
    sys.path.insert(0, str(HERE.parents[1] / d))
import score_166 as s  # noqa: E402
import score_168 as s168  # noqa: E402
from score_170 import parity  # noqa: E402

P = "20261217-lit-029-"
OURS = "20261217-r98-ours3"
PATHWAY_OF = {"R-HSA-1257604": "PIP3_activates_AKT_signaling", "R-HSA-5673001": "RAF_MAP_kinase_cascade",
              "R-HSA-177929": "Signaling_by_EGFR"}


def pathway_key(k):
    """The pathway of a case key, as its stable id (korkut keys carry the id, the others the name)."""
    name_to_id = {v: i for i, v in PATHWAY_OF.items()}
    return k[0] if k[0] in PATHWAY_OF else name_to_id.get(k[0], k[0])


def restrict(arm, pid):
    return {ax: {k: v for k, v in cases.items() if pathway_key(k) == pid} for ax, cases in arm.items()}


def summary(r):
    out = {"primary_net": r["primary_net"]}
    for ax in sorted(k for k in r if isinstance(r[k], dict) and "all" in r[k]):
        a = r[ax]
        out[ax] = {"cases": a["cases"], "fixed": a["all"]["fixed"], "broken": a["all"]["broken"], "net": a["all"]["net"],
                   "right_without": round(a["all"]["accuracy_without"] * a["cases"]) if a["cases"] else 0,
                   "right_with": round(a["all"]["accuracy_with"] * a["cases"]) if a["cases"] else 0,
                   "coverage_gained": a["coverage_gained"], "new_change_calls": a["new"]["change_calls"],
                   "new_change_precision": a["new"]["change_precision"],
                   "previous_fixed": a["previous"]["fixed"], "previous_broken": a["previous"]["broken"],
                   "change_calls": [a["change_calls_base"]["n"], a["change_calls_arm"]["n"]]}
    return out


def main():
    from holdout_report import TUNING_PATHWAYS
    from engagement_161 import marker_names
    import dataset_roles
    dataset_roles.require_role("korkut2015", "fit")
    builds, sha, out_json = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    marks, tuning = marker_names(), set(TUNING_PATHWAYS)

    def arm(name, run="lit187"):
        d = builds / name / "results" / sha / run
        return s.load_arm(d, tuning, marks) if (d / "korkut_cases.tsv").exists() else None

    res = {"pairs": {}, "per_pathway": {}, "missing": []}
    control = arm(P + "without")
    if control is None:
        raise SystemExit("the control run is missing")
    ours, again = arm(OURS), arm(P + "without", "lit187b")
    res["parity_with_our_build"] = ({pid: parity(restrict(ours, pid), restrict(control, pid)) for pid in PATHWAY_OF}
                                    if ours else "not run")
    res["noise"] = parity(control, again) if again else "not run"
    for name in ("with", "direct", "indirect"):
        other = arm(P + name)
        if other is None:
            res["missing"].append(name)
            continue
        res["pairs"][name] = summary(s168.compare(control, other))
        res["per_pathway"][name] = {pid: summary(s168.compare(restrict(control, pid), restrict(other, pid)))
                                    for pid in PATHWAY_OF}
    shuf = []
    for d in sorted(builds.glob(P + "shuf*")):
        o = arm(d.name)
        if o is not None:
            shuf.append(s168.compare(control, o)["primary_net"])
    if "with" in res["pairs"]:
        res["gate"] = s168.gate(res["pairs"]["with"]["primary_net"], shuf)
    out_json.write_text(json.dumps(res, indent=1, default=str))
    for name, r in res["pairs"].items():
        print(f"{name:>8}: primary net {r['primary_net']:+d}  " + "  ".join(
            f"{ax} {v['net']:+d} ({v['fixed']}/{v['broken']}; right {v['right_without']}->{v['right_with']} of {v['cases']})"
            for ax, v in r.items() if isinstance(v, dict)))
        for pid, pr in res["per_pathway"][name].items():
            print(f"          {pid}: primary net {pr['primary_net']:+d}  " + "  ".join(
                f"{ax} {v['net']:+d} ({v['fixed']}/{v['broken']})" for ax, v in pr.items() if isinstance(v, dict)))
    if isinstance(res["noise"], dict):
        print("NOISE  two runs of the control identical:", res["noise"]["identical"])
    if isinstance(res["parity_with_our_build"], dict):
        for pid, p in res["parity_with_our_build"].items():
            print(f"PARITY {pid}: identical {p['identical']}  " + "  ".join(
                f"{ax} differs {len(v['class_differs'])}" for ax, v in p.items() if isinstance(v, dict)))
    print("GATE:", res.get("gate"), " missing:", res["missing"])


if __name__ == "__main__":
    main()
